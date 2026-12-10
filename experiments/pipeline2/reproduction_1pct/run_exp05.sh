#!/usr/bin/env bash
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

EXP="experiments/pipeline2/reproduction_1pct"
BASE="results/pipeline2_article_baseline"
OUT="results/pipeline2_reproduction_1pct/bioc310"

IMG="quay.io/biocontainers/bioconductor-deseq2@sha256:bf831244c1813b1c90c1608e563808d25d7712e808ffc6fa55cf28d764d2d264"

MODE="${1:-full}"
CPUS="${CPUS:-8}"

case "$MODE" in
    full|stats-only) ;;
    *)
        echo "Usage: $0 [full|stats-only]"
        exit 1
        ;;
esac

if [ ! -d "$EXP/R_libs_bioc310/tximport" ]; then
    bash "$EXP/setup_exp05.sh"
fi

mkdir -p "$BASE/quantification" "$OUT"

if [ "$MODE" = "full" ]; then

    echo "Running Pipeline 2 with EXP05 parameters..."

    export NXF_VER=26.10.5

    nextflow run main.nf \
        --study_accession PRJNA483261 \
        --audit_only false \
        --skip_trimming true \
        --cpus "$CPUS" \
        --outdir "$BASE" \
        -resume \
        2>&1 | tee "$BASE/nextflow_exp05.log"

fi

echo "Checking Salmon quantification files..."

N=$(find "$BASE/quantification" \
    -maxdepth 1 -type f \
    -name '*_quant.sf' | wc -l)

if [ "$N" -ne 12 ]; then
    echo "ERROR: Expected 12 quantification files, found $N."
    exit 1
fi

echo "Running EXP05 differential expression analysis..."

docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$PWD":/project \
    -w /project \
    -e R_LIBS_USER="/project/$EXP/R_libs_bioc310" \
    "$IMG" \
    Rscript "$EXP/exp04_diagnostic.R" bioc310 \
    2>&1 | tee "$OUT/exp05.log"

echo "EXP05 completed."

echo "Differential expression results:"
cat "$OUT/summary.tsv"

echo "Transcript intersections:"
cat "$OUT/intersections.tsv"

echo "Results available in: $OUT"
