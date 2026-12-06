#!/usr/bin/env bash

set -euo pipefail

ROOT="$PWD"

BASE=results/pipeline2_article_baseline
OUT=results/pipeline2_repeatability

SAMPLE="${1:-control_group_1_on_33_day_post-infection}"

IMG=quay.io/biocontainers/salmon:1.2.0--hf69c8f4_0

mkdir -p "$OUT/logs"

# Find the original Nextflow quantification task.
mapfile -t TASKS < <(
    find work -name "${SAMPLE}_quant.sf" -type f
)

if [ "${#TASKS[@]}" -ne 1 ]; then
    echo "Expected exactly one original task."
    printf '%s\n' "${TASKS[@]}"
    exit 1
fi

TASK=$(dirname "${TASKS[0]}")

# Confirm that this task produced the baseline result.
cmp "$BASE/quantification/${SAMPLE}_quant.sf" \
    "${TASKS[0]}"

# Resolve the exact inputs used in the original task.
R1=$(realpath "$TASK/${SAMPLE}_1.fastq.gz")
R2=$(realpath "$TASK/${SAMPLE}_2.fastq.gz")
INDEX=$(realpath "$TASK/salmon_index")

test -s "$R1"
test -s "$R2"
test -s "$INDEX/versionInfo.json"

for path in "$R1" "$R2" "$INDEX"; do
    case "$path" in
        "$ROOT"/*) ;;
        *) echo "Input outside project: $path"; exit 1 ;;
    esac
done

echo "Sample: $SAMPLE"
echo "Read 1: $R1"
echo "Read 2: $R2"
echo "Index: $INDEX"

echo "Original command:"
cat "$TASK/.command.sh"

test ! -e "$OUT/$SAMPLE"

docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$ROOT":/project \
    -w /project \
    "$IMG" \
    salmon quant \
    -i "/project/${INDEX#$ROOT/}" \
    -l A \
    -1 "/project/${R1#$ROOT/}" \
    -2 "/project/${R2#$ROOT/}" \
    -p 8 \
    -o "/project/$OUT/$SAMPLE" \
    2>&1 | tee "$OUT/logs/$SAMPLE.log"

test -s "$OUT/$SAMPLE/quant.sf"

echo "Repeat quantification completed."
