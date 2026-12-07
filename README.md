# Reprohackathon : RNA-seq reproducibility

Master 2 BIBS-IA | Université Paris-Saclay | 2026/2027

## 1. Project objectives

The aim of this project is to investigate the reproducibility
of two published RNA-seq studies using Nextflow and Docker.

Besides reproducing the published figures, we investigated
how different methodological choices affect the final results.

| Study | BioProject | Target figures |
|---|---|---|
| Staphylococcus aureus persisters | PRJNA586837 | Figure 3c and Supplementary Figure 3 |
| Mouse brain response to Toxoplasma gondii infection | PRJNA483261 | Figure 2B |

### References

- Peyrusson et al. (2020), Intracellular Staphylococcus aureus
  persisters upon antibiotic exposure.
- Hu et al. (2020), Transcriptomic Profiling of Mouse Brain
  During Acute and Chronic Infections by Toxoplasma gondii Oocysts.
  https://doi.org/10.3389/fmicb.2020.570903

## 2. Team

| Member | Pipeline 1 | Pipeline 2 |
|---|---|---|
| Franck Pan | Metadata, FASTQ download and preprocessing | FASTQ download, preprocessing and Salmon parameter tests |
| Firdaous Elouadi | Reference preparation, Bowtie indexing and mapping | Reference preparation, Salmon indexing, independent reproduction and quantitative validation |
| Klervi Inizan | Samtools, featureCounts and count preparation | Salmon quantification |
| Eloïse Dubois-Delaloge | DESeq2, DEG analysis and MA-plots | DESeq2, DET analysis and Venn diagram |

## 3. Repository organization

Both pipelines share a common Nextflow entry point
and configuration.

- `main.nf`: workflow entry point.
- `nextflow.config`: shared execution parameters.
- `modules/`: bioinformatics processes and Dockerfiles.
- `reproduction_results/pipeline2/`: independent EXP05 results.

The independent experiments and their scripts are available
on the `firdaous-pipeline2-reproduction` branch.

## 4. Requirements

- Git
- Java
- Nextflow
- Docker
- Internet access
- Sufficient disk space for RNA-seq data and intermediate files

The workflows were developed and tested on Ubuntu virtual
machines provided by IFB.

Check your environment:

```bash
java -version
nextflow -version
docker --version
```

## 5. Running the collective workflows

Clone the repository:

```bash
git clone https://github.com/firdaouseloua/Reprohackathon.git
cd Reprohackathon
```

### Pipeline 1 : S. aureus

```bash
nextflow run main.nf \
    --study_accession PRJNA586837 \
    --outdir results/pipeline1 \
    --cpus 8 \
    -resume
```

Main analysis steps:

- Metadata and FASTQ download
- FastQC and preprocessing
- Reference genome CP000253.1
- Bowtie 0.12.7 indexing and alignment
- BAM sorting and indexing with Samtools
- Gene counting with featureCounts

Differential expression analysis and MA-plot generation
are additional downstream analysis steps.

### Pipeline 2 : T. gondii

```bash
nextflow run main.nf \
    --study_accession PRJNA483261 \
    --outdir results/pipeline2 \
    --cpus 8 \
    -resume
```

Main analysis steps:

- Metadata and FASTQ download
- FastQC
- Mouse reference preparation
- Salmon indexing and transcript quantification
- Differential expression analysis with DESeq2
- Venn diagram generation

The collective pipeline uses the GENCODE M25 mouse reference
with genomic decoy sequences.

Salmon 1.2.0 is used with the following options:

- `--gcBias`
- `--seqBias`
- `--validateMappings`

Trimmomatic is implemented but is not executed in the
current Pipeline 2 workflow because the available reads
are already trimmed.

## 6. Reproduction results

### Pipeline 1 : S. aureus

The supplementary results of the article were used
as the reference for quantitative comparison.

| Metric | Result |
|---|---:|
| Published DEGs in the supplementary table | 1479 |
| Reproduced DEGs | 1484 |
| Common DEGs | 1350 |
| DEGs found only in our reproduction | 134 |
| DEGs found only in the article | 129 |
| Direction agreement among common DEGs | 99.1% |
| Pearson correlation of log2FC | 0.921 |
| Spearman correlation of log2FC | 0.927 |

The control replicate R3 showed a lower mapping rate
than the other samples (36.05%).

### Pipeline 2 : T. gondii

Several Salmon parameter combinations and statistical
models were compared.

The best result among these parameter tests was obtained
using `--gcBias --validateMappings` and separate DESeq2
models for each infection stage.

An independent reproduction was also carried out to
investigate additional methodological choices.

This analysis was organized into 13 experimental steps,
including sensitivity analyses and diagnostic tests.

The selected configuration is called EXP05.

## 7. Independent reproduction : EXP05

| Parameter | Selected configuration |
|---|---|
| Reference | Mouse transcriptome, Ensembl Release 100 |
| Genome assembly | GRCm38 |
| Salmon | 1.2.0 |
| Index | k = 31, no decoys |
| Quantification | Paired-end, `-l A -p 8` |
| GC and sequence bias correction | Not explicitly enabled |
| Mapping validation | Salmon default behavior |
| Duplicate sequences | Default Salmon handling |
| R | 3.6.1 |
| DESeq2 | 1.26.0 |
| tximport | 1.14.2 |
| Count import | Rounded estimated counts, `txOut = TRUE` |
| Normalization | DESeq2 size factors, no length offsets |
| Statistical model | Separate models for D11 and D33 |
| Pre-filtering | None |
| Independent filtering | Enabled, `alpha = 0.05` |
| Cook's distance filter | Enabled |
| LFC shrinkage | Not applied |
| Significance threshold | Adjusted p-value < 0.05 |
| Fold change threshold | Absolute log2FC > 1.5 |

### Comparison with the article

| Category | Published | EXP05 |
|---|---:|---:|
| D11 UP | 789 | 795 |
| D11 DOWN | 147 | 150 |
| D33 UP | 1908 | 1908 |
| D33 DOWN | 173 | 169 |
| Shared UP | 618 | 620 |
| Shared DOWN | 6 | 5 |
| D11 UP / D33 DOWN | 2 | 2 |
| D11 DOWN / D33 UP | 2 | 2 |

### Quantitative validation

Two complementary count error metrics were used:

- MAPE: mean absolute percentage error across the four
  main DET categories, giving equal weight to each category.
- Weighted global error: sum of absolute count differences
  divided by the total number of published DET occurrences.

Both metrics exclude the additional Venn intersections.

| Metric | Best Salmon parameter test | EXP05 |
|---|---:|---:|
| MAPE | 1.9016% | 1.2784% |
| Weighted global error | 2.5522% | 0.4309% |
| Mean Jaccard similarity | Not evaluated | 98.4515% |
| Precision | Not evaluated | 99.4375% |
| Recall | Not evaluated | 99.6023% |
| F1-score | Not evaluated | 99.5198% |

EXP05 recovered 3005 of the 3017 published DET occurrences
with the same direction of regulation.

Although the global count error is below 1%, not all
individual categories satisfy this tolerance.

### Reproduced Venn diagram

![EXP05 Venn diagram](reproduction_results/pipeline2/Venn_Fig2B_EXP05.png)

The figure reuses the visualization implementation
developed for the collective pipeline.

### Experimental analysis

The experimental steps investigated:

- Separate and global statistical models.
- Count import and normalization methods.
- Historical R and DESeq2 versions.
- Cook's distance filtering.
- Duplicate transcript sequences.
- Fold change shrinkage.
- Low-count pre-filtering.
- Salmon repeatability.

The scripts are available here:

[Independent experiments](https://github.com/firdaouseloua/Reprohackathon/tree/firdaous-pipeline2-reproduction/experiments/pipeline2/reproduction_1pct)

[EXP05 results and documentation](reproduction_results/pipeline2/)

## 8. Regenerating the quantitative validation

The quantitative analysis can be repeated directly from
the saved transcript tables, without downloading FASTQ
files or rerunning Salmon and DESeq2.

Once the validation directory is available in the
checked-out branch, run:

```bash
cd reproduction_results/pipeline2/validation

python3 -m venv .venv
source .venv/bin/activate

pip install -r requirements.txt
python quantitative_analysis.py
```

Generated files:

- `quantitative_validation.pdf`
- `quantitative_validation.png`
- `error_comparison.tsv`
- `identity_metrics.tsv`

The EXP05 metrics are recalculated from the transcript
identifiers. The other experimental counts are taken
from previously recorded results.

This validation was successfully repeated on a new IFB VM.

## 9. Limitations

The published methods do not provide all the parameters
required for an exact reproduction.

For Pipeline 2, the influence of the reference and decoy
sequences was not evaluated independently.

Repeated Salmon quantification of one sample showed
small numerical differences. Their impact on the final
differential expression analysis was not evaluated.

The exact provenance of the EXP05 reference FASTA
could not be fully verified.

EXP05 is an independent experimental configuration.
Its complete integration into the collective Nextflow
workflow remains to be validated.

The quantitative validation reproduces the comparison
of saved results, not the entire analysis from FASTQ files.

## Authors

Eloïse Dubois-Delaloge, Franck Pan, Klervi Inizan
and Firdaous Elouadi.

Master 2 BIBS-IA
Université Paris-Saclay
