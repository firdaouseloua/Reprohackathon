# Pipeline 1 - Quantitative reproducibility analysis

Author: Firdaous Elouadi

## Objective

Evaluate the robustness of the Staphylococcus aureus
RNA-seq analysis and investigate the influence of
individual control replicates on differential expression.

## Inputs

- Six featureCounts files
- Six Bowtie/Samtools mapping statistics files
- Three control and three persister replicates

Inputs are located in:
results/pipeline1_team_baseline/

## Methods

- DESeq2 normalization
- Differential expression: adjusted p-value < 0.05
- Leave-one-out analysis of the three control replicates
- Jaccard similarity
- Spearman correlation of log2 fold changes
- Confusion matrices, precision, recall and F1-score

The full six-sample analysis is used as the comparator,
not as biological ground truth.

Genes with missing adjusted p-values in either analysis
are excluded from the confusion matrices.

## Execution

Run from the root of the repository:

docker run --rm \
  -v "$PWD":/project \
  -w /project \
  reprohack-deseq2:fonts \
  Rscript experiments/pipeline1/quantitative_analysis/analysis.R

The historical Docker image must be available locally.
Software versions are recorded in tables/session_info.txt.

## Main results

- Baseline: 1484 significant genes
- Without Control R1: 1419
- Without Control R2: 1351
- Without Control R3: 1855

Control R3 has the lowest mapping rate (36.05%).
Its exclusion produces the largest change in DEG selection.

## Outputs

- figures/: quantitative analysis and reproduced MA plots
- tables/: numerical results and software versions
- analysis.R: quantitative analysis script

The MA plots were generated separately using
plots/pipeline1/deseq2_pipe1.R.
