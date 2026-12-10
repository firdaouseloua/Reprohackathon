#!/usr/bin/env bash
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

EXP="experiments/pipeline2/reproduction_1pct"

IMG="quay.io/biocontainers/bioconductor-deseq2@sha256:bf831244c1813b1c90c1608e563808d25d7712e808ffc6fa55cf28d764d2d264"

TXIMPORT_COMMIT="ac0c64b36a6d66487dfad0b26dc5032bd1fa2548"

mkdir -p "$EXP/R_libs_bioc310"

echo "Downloading historical DESeq2 environment..."

docker pull "$IMG"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT

git clone --branch RELEASE_3_10 \
    https://git.bioconductor.org/packages/tximport \
    "$TMP_DIR/tximport"

git -C "$TMP_DIR/tximport" checkout "$TXIMPORT_COMMIT"

echo "Installing tximport 1.14.2..."

docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$PWD":/project \
    -v "$TMP_DIR/tximport":/src/tximport:ro \
    -w /project \
    "$IMG" \
    R CMD INSTALL \
    -l "/project/$EXP/R_libs_bioc310" \
    /src/tximport

echo "Checking package versions..."

docker run --rm \
    -v "$PWD":/project \
    -w /project \
    -e R_LIBS_USER="/project/$EXP/R_libs_bioc310" \
    "$IMG" \
    Rscript -e '
        library(DESeq2)
        library(tximport)

        stopifnot(
            getRversion() == "3.6.1",
            packageVersion("DESeq2") == "1.26.0",
            packageVersion("tximport") == "1.14.2"
        )

        sessionInfo()
    '

echo "EXP05 environment ready."
