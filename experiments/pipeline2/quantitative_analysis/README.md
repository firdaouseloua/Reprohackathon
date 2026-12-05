# Pipeline 2 - Quantitative reproducibility analysis

Author: Firdaous Elouadi

## Objective

Investigate the impact of statistical selection criteria
on transcript-level differential expression in mouse
brain following Toxoplasma gondii infection.

## Methods

- Salmon 1.2.0 quantification
- Transcript-level analysis using tximport (txOut = TRUE)
- DESeq2 historical environment
- 12 samples, 4 groups, 3 replicates per group
- Raw versus adjusted p-value comparison
- Sensitivity analysis across 36 threshold combinations
- Confusion matrices and agreement metrics
- Expression boxplots and volcano plots

## Main results

The original baseline transcript sets were reproduced exactly.

Day 11:
- Adjusted p-value: 1091 DETs
- Raw p-value: 2587 DETs

Day 33:
- Adjusted p-value: 2031 DETs
- Raw p-value: 3771 DETs

Changing the fold-change operator from > to >=
at 1.5 did not affect the results.

The confusion matrices measure agreement between
statistical selection rules, not biological accuracy.

## Execution

Run from the repository root:

docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$PWD":/project \
  -w /project \
  reprohack-deseq2:fonts \
  Rscript experiments/pipeline2/quantitative_analysis/analysis.R

The script requires the 12 Salmon quantification files
and original DET tables in results/pipeline2_article_baseline/.

The historical Docker image must be available locally.

## Outputs

- analysis.R: quantitative analysis code
- figures/: generated figures and reproduced Venn diagram
- tables/: numerical results and software versions

The original Venn diagram was generated using
modules/deseq2/deseq2_pipe2_independent.R.

Complete transcript-level results are saved locally in
results/pipeline2_quantitative_full/ and are not tracked.
