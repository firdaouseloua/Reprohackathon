import csv
import re
from pathlib import Path
from statistics import correlation
from openpyxl import load_workbook

EXP = Path("experiments/pipeline2/reproduction_1pct")
OUT = EXP / "exp01_paper_comparison"
OUT.mkdir(exist_ok=True)

BEST = "original_offset__alpha_005"

# Remove Ensembl version suffix only for matching
def stable_id(value):
    return re.sub(r"\.\d+$", "", str(value).strip())


def insert_unique(data, key, value):
    if key in data:
        raise ValueError(f"Duplicate transcript ID: {key}")
    data[key] = value


def save_tsv(name, rows):
    if not rows:
        return
    with open(OUT / name, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)


# 1. Load published results
wb = load_workbook(
    EXP / "paper/Table_1.XLSX",
    read_only=True,
    data_only=True
)

paper = {}

for day, sheet in [("d11", "Acute"), ("d33", "Chronic")]:
    rows = iter(wb[sheet].values)
    header = next(rows)
    paper[day] = {}

    for values in rows:
        row = dict(zip(header, values))

        if not row["Transcript ID"]:
            continue

        tid = stable_id(row["Transcript ID"])

        lfc = float(row["Log2 (FoldChange)"])

        direction = {
            "upregulated": "up",
            "downregulated": "down"
        }[str(row["Catergery"]).strip().lower()]

        assert direction == ("up" if lfc > 0 else "down")

        insert_unique(paper[day], tid, {
            "gene": row["Gene Symbol"],
            "lfc": lfc,
            "padj": float(row["Adjusted P-value"]),
            "direction": direction
        })

wb.close()


# 2. Load our significant transcript tables
def load_ours(config):
    result = {}

    for day in ["d11", "d33"]:
        result[day] = {}

        path = EXP / "exp03_details" / f"{config}_{day}.tsv"

        with open(path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                tid = stable_id(row["transcript"])
                lfc = float(row["log2FoldChange"])

                insert_unique(result[day], tid, {
                    "original_id": row["transcript"],
                    "lfc": lfc,
                    "padj": float(row["padj"]),
                    "direction": "up" if lfc > 0 else "down"
                })

    return result


# 3. Generate transcript sets
def get_sets(data):
    sets = {}

    for day in ["d11", "d33"]:
        for direction in ["up", "down"]:
            sets[f"{day}_{direction}"] = {
                tid for tid, row in data[day].items()
                if row["direction"] == direction
            }

    for direction in ["up", "down"]:
        sets[f"shared_{direction}"] = (
            sets[f"d11_{direction}"] &
            sets[f"d33_{direction}"]
        )

    return sets


published = get_sets(paper)

print("\n===== PUBLISHED COUNTS =====")

for category, ids in published.items():
    print(category, len(ids))

print("\n===== PUBLISHED CROSS-DIRECTION OVERLAPS =====")
print("D11 UP / D33 DOWN:",
      len(published["d11_up"] & published["d33_down"]))
print("D11 DOWN / D33 UP:",
      len(published["d11_down"] & published["d33_up"]))


# 4. Compare all EXP03 configurations
configs = sorted(
    p.name.removesuffix("_d11.tsv")
    for p in (EXP / "exp03_details").glob("*_d11.tsv")
)

assert len(configs) == 12

metrics = []
ranking = []

for config in configs:
    ours = get_sets(load_ours(config))
    scores = []
    errors = []

    for category, expected in published.items():
        observed = ours[category]

        tp = len(expected & observed)
        fn = len(expected - observed)
        fp = len(observed - expected)

        jaccard = tp / (tp + fn + fp)
        error = 100 * abs(len(expected) - len(observed)) / len(expected)

        errors.append(error)

        if not category.startswith("shared"):
            scores.append(jaccard)

        metrics.append({
            "config": config,
            "category": category,
            "paper": len(expected),
            "ours": len(observed),
            "TP": tp,
            "FN": fn,
            "FP": fp,
            "precision": round(tp / len(observed), 6) if observed else 0,
            "recall": round(tp / len(expected), 6),
            "F1": round(2 * tp / (2 * tp + fp + fn), 6),
            "Jaccard": round(jaccard, 6),
            "count_error_pct": round(error, 4)
        })

    ranking.append({
        "config": config,
        "mean_Jaccard": round(sum(scores) / len(scores), 6),
        "targets_achieved": sum(e <= 1 for e in errors),
        "mean_count_error_pct": round(sum(errors) / len(errors), 4)
    })

ranking.sort(key=lambda x: -x["mean_Jaccard"])

save_tsv("all_metrics.tsv", metrics)
save_tsv("identity_ranking.tsv", ranking)

save_tsv(
    "best_config_metrics.tsv",
    [r for r in metrics if r["config"] == BEST]
)


# 5. Investigate missing and additional transcripts
ours = load_ours(BEST)
our_sets = get_sets(ours)

missing = []
additional = []

for day in ["d11", "d33"]:
    for direction in ["up", "down"]:
        category = f"{day}_{direction}"

        for tid in sorted(published[category] - our_sets[category]):
            p = paper[day][tid]
            o = ours[day].get(tid, {})

            missing.append({
                "category": category,
                "transcript": tid,
                "gene": p["gene"],
                "paper_log2FC": p["lfc"],
                "paper_padj": p["padj"],
                "our_selected_direction": o.get("direction", "not_selected")
            })

        for tid in sorted(our_sets[category] - published[category]):
            o = ours[day][tid]

            additional.append({
                "category": category,
                "transcript": tid,
                "original_id": o["original_id"],
                "our_log2FC": o["lfc"],
                "our_padj": o["padj"]
            })

save_tsv("missing_transcripts.tsv", missing)
save_tsv("additional_transcripts.tsv", additional)


# 6. Investigate shared downregulated transcripts
shared = []

ids = published["shared_down"] | our_sets["shared_down"]

for tid in sorted(ids):
    row = {
        "transcript": tid,
        "paper_shared_down": tid in published["shared_down"],
        "our_shared_down": tid in our_sets["shared_down"]
    }

    for day in ["d11", "d33"]:
        p = paper[day].get(tid, {})
        o = ours[day].get(tid, {})

        row[f"{day}_gene"] = p.get("gene", "NA")
        row[f"{day}_paper_lfc"] = p.get("lfc", "NA")
        row[f"{day}_paper_padj"] = p.get("padj", "NA")
        row[f"{day}_our_lfc"] = o.get("lfc", "not_selected")
        row[f"{day}_our_padj"] = o.get("padj", "not_selected")

    shared.append(row)

save_tsv("shared_down_diagnostic.tsv", shared)


# 7. Fold-change agreement
print("\n===== LOG2FC CORRELATIONS =====")

for day in ["d11", "d33"]:
    common = sorted(set(paper[day]) & set(ours[day]))

    x = [paper[day][tid]["lfc"] for tid in common]
    y = [ours[day][tid]["lfc"] for tid in common]

    print(day, "Common DETs:", len(common),
          "Pearson r:", round(correlation(x, y), 6)
          if len(common) > 1 else "NA")


print("\n===== SHARED DOWNREGULATED =====")

for row in shared:
    print(row["transcript"],
          "Paper:", row["paper_shared_down"],
          "Ours:", row["our_shared_down"],
          "Gene:", row["d11_gene"])


print("\nAll comparison tables saved in:", OUT)
