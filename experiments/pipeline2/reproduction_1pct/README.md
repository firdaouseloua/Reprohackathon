# Pipeline 2 - Quantitative reproducibility analysis

## Objective

Reproduce the differential transcript expression results
reported in Figure 2B of the original article.

Original article:
https://doi.org/10.3389/fmicb.2020.570903

## Experiments

| Experiment | Objective | Conclusion |
|---|---|---|
| EXP01 | Compare published transcript identities | Transcript-level comparison established |
| EXP02 | Separate D11 and D33 statistical models | Retained |
| EXP03 | Compare normalization strategies | Direct estimated counts retained |
| EXP04 | Investigate statistical discrepancies | Reference configuration |
| EXP05 | Historical R and DESeq2 environment | Final configuration |
| EXP06 | Investigate Cook's distance | Default filtering retained |
| EXP07 | Investigate absent transcripts | Salmon duplicate removal identified |
| EXP08 | Compare duplicate representatives | Differences partially explained |
| EXP09 | Retain duplicate transcripts | Not retained |
| EXP10 | Investigate read preprocessing | Skipped; FASTQ files already trimmed |
| EXP11 | Beta prior and LFC shrinkage | Not retained |
| EXP12 | Transcript pre-filtering | Not retained |
| EXP13 | Salmon repeatability | Preliminary single-sample experiment |

## Final configuration

- Reference: Ensembl Release 100 mouse transcriptome
- Input: already-trimmed paired-end FASTQ files
- Salmon 1.2.0
- K-mer size: 31
- Default duplicate handling
- R 3.6.1
- DESeq2 1.26.0
- tximport 1.14.2
- Transcript-level differential expression
- Independent models for D11 and D33
- Rounded Salmon estimated counts without length offsets
- No additional transcript pre-filtering
- Default independent filtering
- Default Cook's distance filtering
- betaPrior = FALSE
- No LFC shrinkage
- Adjusted p-value < 0.05
- Absolute log2 fold change > 1.5

## Final results (EXP05)

| Category | Published | Reproduced |
|---|---:|---:|
| D11 UP | 789 | 795 |
| D11 DOWN | 147 | 150 |
| D33 UP | 1908 | 1908 |
| D33 DOWN | 173 | 169 |
| Shared UP | 618 | 620 |
| Shared DOWN | 6 | 5 |
| UP to DOWN | 2 | 2 |
| DOWN to UP | 2 | 2 |

- Overall absolute count error: 0.43%
- Mean Jaccard similarity: 98.45%
- D11 log2FC Pearson correlation: 0.9999894
- D33 log2FC Pearson correlation: 0.9963593
- Individual set-size and intersection targets within 1%: 5/8
- Exclusive Venn regions within 1%: 4/8

## Remaining limitations

Three published transcript identifiers were discarded
during Salmon indexing because of identical sequences.

Keeping duplicate transcripts reduced overall agreement
with the published results.

Gpm6b was excluded at D33 due to an influential observation
detected by Cook's distance.

Disabling Cook's filtering increased the number of DETs
and reduced agreement with the article.

The exact statistical environment and all parameters used
by the authors could not be established.

The overall count error is below 1%, but the individual
relative errors are not all below 1%.

## Figures

Final figures and quantitative comparison tables are
available in plots/pipeline2_final/.

The plotting script reads existing results without
rerunning Salmon or DESeq2.

## Reproducing EXP05

### Requirements

- Linux or WSL2
- Docker and Git
- Java 21
- Nextflow 26.10.5
- Sufficient memory and disk space

### Clone the repository

    git clone -b firdaous-exp05-reproducible https://github.com/firdaouseloua/Reprohackathon.git
    cd Reprohackathon

### Full reproduction

    bash experiments/pipeline2/reproduction_1pct/run_exp05.sh full

### Reproduction from existing Salmon quantifications

Place the 12 compatible *_quant.sf files in:

    results/pipeline2_article_baseline/quantification/

Then run:

    bash experiments/pipeline2/reproduction_1pct/run_exp05.sh stats-only

### Historical environment

- R 3.6.1
- DESeq2 1.26.0
- tximport 1.14.2
- Salmon 1.2.0
- Ensembl Release 100
- K-mer size 31
- No additional trimming

EXP05 reuses exp04_diagnostic.R in the historical
Bioconductor 3.10 environment.

Both offset and no_offset methods are computed.
The retained configuration is no_offset.
Standard DESeq2 normalization remains enabled.

### Output directory

    results/pipeline2_reproduction_1pct/bioc310/

### Expected historical results

| Category | EXP05 |
|---|---:|
| D11 UP | 795 |
| D11 DOWN | 150 |
| D33 UP | 1908 |
| D33 DOWN | 169 |
| Shared UP | 620 |
| Shared DOWN | 5 |
| UP to DOWN | 2 |
| DOWN to UP | 2 |

- Overall count error: 0.4309%
- Mean Jaccard similarity: 98.45%

### Validation status

The historical R environment has been restored and verified.
The Nextflow workflow has passed syntax validation.
An independent end-to-end rerun is in progress.
The values above are historical validation targets.
