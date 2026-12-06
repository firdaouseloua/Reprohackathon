import os
import csv
import shlex
import shutil
import filecmp
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path.cwd().resolve()

BASE = ROOT / "results/pipeline2_article_baseline"
OUT = ROOT / "results/pipeline2_keepduplicates"

REF = BASE / "reference_files/mouse_transcripts.fa"
INDEX = OUT / "salmon_index"
QUANT = OUT / "quantification"
LOGS = OUT / "logs"

IMAGE = "quay.io/biocontainers/salmon:1.2.0--hf69c8f4_0"

for directory in [OUT, QUANT, LOGS]:
    directory.mkdir(parents=True, exist_ok=True)

assert REF.is_file()

# Verify the reference used by the original index task.
original_ref = (
    ROOT / "work/6e/e7e7187e61e95bfb520f25c65682a5"
    / "mouse_transcripts.fa"
)

assert filecmp.cmp(REF, original_ref, shallow=False)

def docker_path(path):
    return "/project/" + str(path.resolve().relative_to(ROOT))

def run_salmon(args, log):
    command = [
        "docker", "run", "--rm",
        "--user", f"{os.getuid()}:{os.getgid()}",
        "-v", f"{ROOT}:/project",
        "-w", "/project",
        IMAGE, "salmon"
    ] + args

    with open(log, "w") as f:
        f.write(shlex.join(command) + "\n\n")
        f.flush()

        subprocess.run(
            command,
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True
        )

# Recover the exact original FASTQ inputs.
samples = []

baseline_files = sorted(
    (BASE / "quantification").glob("*_quant.sf")
)

assert len(baseline_files) == 12

for q in baseline_files:

    prefix = q.name.removesuffix("_quant.sf")

    candidates = [
        p for p in (ROOT / "work").glob("*/*/" + q.name)
        if (p.parent / ".command.sh").is_file()
    ]

    assert len(candidates) == 1, (q.name, candidates)

    task_quant = candidates[0]
    task = task_quant.parent

    assert filecmp.cmp(q, task_quant, shallow=False)

    command_text = (task / ".command.sh").read_text()
    command_text = command_text.replace("\\\n", " ")

    commands = [
        shlex.split(line.strip())
        for line in command_text.splitlines()
        if line.strip().startswith("salmon quant ")
    ]

    assert len(commands) == 1

    expected = [
        "salmon", "quant",
        "-i", "salmon_index",
        "-l", "A",
        "-1", prefix + "_1.fastq.gz",
        "-2", prefix + "_2.fastq.gz",
        "-p", "8",
        "-o", prefix + "_quant"
    ]

    assert commands[0] == expected, commands[0]

    r1 = (task / (prefix + "_1.fastq.gz")).resolve()
    r2 = (task / (prefix + "_2.fastq.gz")).resolve()

    assert r1.is_file() and r2.is_file()

    # Check that both inputs are accessible in Docker.
    docker_path(r1)
    docker_path(r2)

    samples.append((prefix, r1, r2))

with open(OUT / "input_manifest.tsv", "w") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["sample", "read1", "read2"])
    writer.writerows(samples)

print("Verified original FASTQ pairs:", len(samples))

for prefix, r1, r2 in samples:
    print(prefix)

# Audit-only mode by default.
if "--run" not in sys.argv:
    print("\nInput audit successful. No quantification launched.")
    sys.exit(0)

# Build the alternative index.
marker = OUT / "index_complete"

if not marker.exists():

    assert not INDEX.exists(), (
        "Incomplete index already exists. Inspect logs first."
    )

    print("\nBuilding index with --keepDuplicates", flush=True)

    run_salmon([
        "index",
        "-t", docker_path(REF),
        "-i", docker_path(INDEX),
        "-k", "31",
        "-p", "4",
        "--keepDuplicates"
    ], LOGS / "index.log")

    assert (INDEX / "versionInfo.json").is_file()
    marker.touch()

print("Index ready.", flush=True)

# Quantify one sample.
def quantify(sample):

    prefix, r1, r2 = sample

    destination = QUANT / (prefix + "_quant.sf")
    sample_dir = OUT / "salmon_runs" / prefix

    if destination.is_file() and destination.stat().st_size > 0:
        print("Already completed:", prefix, flush=True)
        return

    assert not sample_dir.exists(), (
        "Incomplete sample directory:", sample_dir
    )

    sample_dir.parent.mkdir(exist_ok=True)

    print("Starting:", prefix, flush=True)

    run_salmon([
        "quant",
        "-i", docker_path(INDEX),
        "-l", "A",
        "-1", docker_path(r1),
        "-2", docker_path(r2),
        "-p", "8",
        "-o", docker_path(sample_dir)
    ], LOGS / (prefix + ".log"))

    source = sample_dir / "quant.sf"

    assert source.is_file()
    assert source.stat().st_size > 0

    temporary = destination.with_suffix(".tmp")
    shutil.copyfile(source, temporary)
    temporary.replace(destination)

    print("Completed:", prefix, flush=True)

# Two samples in parallel: 2 x 8 threads.
with ThreadPoolExecutor(max_workers=2) as executor:
    list(executor.map(quantify, samples))

assert len(list(QUANT.glob("*_quant.sf"))) == 12

print("\nAll 12 quantifications completed.")
print("Results:", QUANT)
