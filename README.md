# Reprohackathon : RNA-seq reproducibility

Master 2 BIBS-IA | Université Paris-Saclay | 2026-2027

## 1. Project objectives

This project was developed as part of our workflow course.
Its main objective is to investigate the reproducibility of two
published RNA-seq studies using Nextflow and Docker.

We implemented two RNA-seq pipelines, compared our results with
the published data and investigated the methodological choices
that could explain the remaining differences.

Both pipelines share the same `main.nf` and `nextflow.config`.
The workflow is selected using the corresponding BioProject accession.

## 2. Articles

### Pipeline 1 : Staphylococcus aureus

Peyrusson et al. (2020).
Intracellular Staphylococcus aureus persisters upon antibiotic exposure.

The study investigates gene expression changes associated with
intracellular bacterial persistence following antibiotic treatment.

- BioProject: PRJNA586837
- GEO accession: GSE139659
- Number of samples: 6
- Experimental groups: control and intracellular persisters
- Target figures: Figure 3c and Supplementary Figure 3

### Pipeline 2 : Toxoplasma gondii

Hu et al. (2020).
Transcriptomic Profiling of Mouse Brain During Acute and Chronic
Infections by Toxoplasma gondii Oocysts.

https://doi.org/10.3389/fmicb.2020.570903

The study investigates the mouse brain transcriptomic response
during acute and chronic infections.

- BioProject: PRJNA483261
- Number of samples: 12
- Infection stages: day 11 and day 33
- Three biological replicates per condition and infection stage
- Target figure: Figure 2B

## 3. Team and task distribution

| Member | Pipeline 1 | Pipeline 2 |
|---|---|---|
| Franck Pan | Metadata, FASTQ download and Cutadapt | Metadata, FASTQ download, Trimmomatic and Salmon parameter tests |
| Firdaous Elouadi | Reference genome, Bowtie indexing and mapping | Reference preparation, Salmon indexing, independent reproduction and quantitative validation |
| Klervi Inizan | Samtools, featureCounts and count preparation | Salmon quantification |
| Eloïse Dubois-Delaloge | DESeq2, DEG analysis and MA-plots | DESeq2, DET analysis and visualization |

The different modules were developed separately before being
integrated into a shared Nextflow workflow.

## 4. Repository organization

```text
Reprohackathon/
├── main.nf
├── nextflow.config
├── README.md
├── modules/
└── reproduction_results/
    └── pipeline2/
```

- `main.nf`: shared workflow entry point.
- `nextflow.config`: execution parameters and configuration.
- `modules/`: Nextflow processes, analysis scripts and Dockerfiles.
- `reproduction_results/`: saved independent reproduction results.

Additional experimental scripts are available on the dedicated
reproduction branches.

## 5. Requirements

The workflows were developed and tested on Ubuntu virtual machines
provided by the Institut Français de Bioinformatique (IFB).

Required software:

- Git
- Java 21
- Nextflow (DSL2)
- Docker

Internet access is required to download sequencing data, reference
sequences and container images.

Sufficient disk space is also required to store the FASTQ files,
reference indexes and intermediate results.

Check your installation:

```bash
git --version
java -version
nextflow -version
docker --version
docker info
```

The bioinformatics tools are executed in Docker containers.
They do not need to be installed individually on the host machine.

## 6. Installation

Clone the repository:

```bash
git clone https://github.com/firdaouseloua/Reprohackathon.git
cd Reprohackathon
```

## 7. Running the workflows

### Pipeline 1 : S. aureus

```bash
nextflow run main.nf \
    --study_accession PRJNA586837 \
    --outdir results/pipeline1 \
    --cpus 8 \
```

### Pipeline 2 : T. gondii

```bash
nextflow run main.nf \
    --study_accession PRJNA483261 \
    --outdir results/pipeline2 \
    --cpus 8 \
```

### Execution parameters

| Parameter | Description |
|---|---|
| `--study_accession` | Selects the study and corresponding workflow |
| `--outdir` | Output directory |
| `--cpus` | Available CPU resources |
| `-resume` | Automatically reuses previously completed processes; always on by default in the config |

The number of CPUs can be adjusted according to the available
computational resources.

Nextflow also generates execution reports, traces, timelines
and workflow diagrams in the output directory.

## 8. Pipeline 1 : Methods

### Workflow overview

```text
Metadata and FASTQ download
          |
        FastQC
          |
       Cutadapt
          |
    Bowtie alignment <--- Reference genome and index
          |
       Samtools
          |
    featureCounts <--- Genome annotation
          |
        DESeq2
          |
       MA-plots
```

### Tools and parameters

| Step | Tool | Version / parameters |
|---|---|---|
| Data retrieval | fastq-dl | 4.0.1 |
| Quality control | FastQC | 0.12.1 |
| Preprocessing | Cutadapt | 1.11 |
| Reference genome | NCBI | CP000253.1 |
| Indexing and alignment | Bowtie | 0.12.7 |
| BAM processing | Samtools | 1.21 |
| Gene counting | featureCounts | 1.4.6-p3 |
| Differential expression | DESeq2 | 1.16.1 |
| Statistical environment | R | 3.4.1 |

The reference genome corresponds to Staphylococcus aureus NCTC 8325.

Bowtie and Samtools are combined to avoid storing large intermediate
SAM files. The alignment process produces sorted and indexed BAM files.

Gene counts are obtained using featureCounts with the parameters
described in the article:

```text
-t gene -g ID -s 1
```

Differentially expressed genes are selected using:

```text
Adjusted p-value < 0.05
```

### Preprocessing

The available sequencing reads already showed good overall quality.

Cutadapt is implemented and called by the current collective workflow.
However, the analysis described in the report omitted an additional
trimming step.

The current main workflow produces gene counts. Differential expression
analysis and MA-plot generation were performed as downstream analyses.

## 9. Pipeline 2 : Methods

### Workflow overview

```text
Metadata and FASTQ download
          |
        FastQC
          |
 Salmon quantification <--- Mouse reference and Salmon index
          |
        DESeq2
          |
     DET comparison
```

Trimmomatic is implemented but is not called by the current workflow,
as the available sequencing reads were already cleaned.

The analysis focuses on the mouse transcriptome, not the parasite
transcriptome.

### Tools and parameters

| Step | Tool | Version / parameters |
|---|---|---|
| Data retrieval | fastq-dl | 4.0.1 |
| Quality control | FastQC | 0.12.1 |
| Preprocessing module | Trimmomatic | 0.39 |
| Reference | GENCODE | Mouse release M25, GRCm38 |
| Indexing | Salmon | 1.2.0, k = 31 |
| Quantification | Salmon | 1.2.0 |
| Differential expression | DESeq2 | 1.16.1 |

### Collective reference preparation

The collective pipeline uses the GENCODE M25 mouse transcriptome
and the corresponding reference genome.

Genomic decoy sequences are included in the Salmon index to limit
incorrect assignment of reads to annotated transcripts.

The reference index is built once and reused for all samples.

### Quantification

The collective workflow uses paired-end quantification with automatic
library type detection and the following Salmon options:

```text
-l A
--gcBias
--seqBias
--validateMappings
```

Several combinations of bias correction options were evaluated
during the project.

### Differential expression analysis

Transcript abundances are imported using tximport.

The collective workflow uses a global DESeq2 model containing
the twelve samples, with separate contrasts for the two infection stages.

The independent reproduction also evaluates statistical models fitted
separately for day 11 and day 33.

The selected significance criteria are:

```text
Adjusted p-value < 0.05
Absolute log2 fold change > 1.5
```

## 10. Results : Pipeline 1

Our differential expression results were compared with the
supplementary data provided by the authors.

| Metric | Result |
|---|---:|
| Published DEGs in the supplementary table | 1479 |
| Reproduced DEGs | 1484 |
| Common DEGs | 1350 |
| DEGs specific to our reproduction | 134 |
| DEGs specific to the article | 129 |
| Direction agreement among common DEGs | 99.1% |
| Pearson correlation of log2FC | 0.921 |
| Spearman correlation of log2FC | 0.927 |

The manuscript reports 1477 DEGs, while our comparison uses
the 1479 DEGs from the supplementary results.

### Mapping quality

| Sample | Mapping rate |
|---|---:|
| Control R1 | 67.31% |
| Control R2 | 77.15% |
| Control R3 | 36.05% |
| Persister R1 | 63.44% |
| Persister R2 | 61.49% |
| Persister R3 | 61.83% |

Control R3 shows a lower sequencing depth and mapping rate than
the other samples.

Differences in gene counts were investigated, particularly for
the 12 common DEGs showing opposite directions of regulation.

The exact origin of these differences remains uncertain.

## 11. Results : Pipeline 2

### Salmon parameter experiments

Different Salmon bias correction options and statistical
models were compared.

The best configuration among these tests used
`--gcBias --validateMappings` with separate statistical models
for each infection stage.

An independent reproduction was also carried out to investigate
the influence of additional methodological choices.

### Independent reproduction

The independent analysis was organized into 13 experimental
and diagnostic steps.

| Experiment | Objective | Main observation |
|---|---|---|
| EXP01 | Comparison with published transcript identifiers | Identity-based validation |
| EXP02 | Separate statistical models | Global error reduced to 0.76% |
| EXP03 | Count import and normalization | Better agreement without length offsets |
| EXP04 | R 3.4.1 and DESeq2 1.16.1 | Global error: 0.46% |
| EXP05 | R 3.6.1 and DESeq2 1.26.0 | Global error: 0.43% |
| EXP06 | Cook's distance filtering | Disabling the filter increases the number of DETs |
| EXP07 | Missing transcript identifiers | Three identifiers explained by duplicate sequences |
| EXP08 | Duplicate transcript representatives | Retained representatives identified |
| EXP09 | Salmon keepDuplicates option | Lower Jaccard similarity |
| EXP10 | Preprocessing verification | No additional trimming performed |
| EXP11 | Fold change shrinkage | Lower agreement with published results |
| EXP12 | Low-count pre-filtering | Lower agreement with published results |
| EXP13 | Salmon repeatability | Small numerical differences between two quantifications |

EXP05 was selected as the final independent configuration.

## 12. EXP05 : Selected configuration

EXP05 is an independent experimental configuration and should
not be confused with the default collective workflow.

| Parameter | Configuration |
|---|---|
| Reference | Mouse transcriptome, Ensembl Release 100 (GRCm38) |
| Preprocessing | No additional trimming |
| Salmon | 1.2.0 |
| Index | `-k 31 -p 4`, no decoys |
| Quantification | Paired-end, `-l A -p 8` |
| GC bias correction | Disabled |
| Sequence bias correction | Disabled |
| Mapping validation | Salmon 1.2.0 default behavior |
| Duplicate sequences | Default Salmon handling |
| R | 3.6.1 |
| DESeq2 | 1.26.0 |
| tximport | 1.14.2 |
| Count import | `txOut = TRUE`, rounded estimated counts |
| Normalization | DESeq2 size factors, no length offsets |
| Statistical model | Separate models for D11 and D33 |
| Model design | `~ infection` |
| Pre-filtering | None |
| Independent filtering | Enabled |
| Alpha | 0.05 |
| Cook's distance filter | Enabled |
| Beta prior | Disabled |
| LFC shrinkage | Not applied |
| Adjusted p-value threshold | < 0.05 |
| Absolute log2FC threshold | > 1.5 |

### Comparison of transcript counts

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

Although the global count error is below 1%, only five of
the eight reported categories and intersections individually
satisfy this tolerance.

## 13. Quantitative validation

Two complementary error metrics were used to compare the
four main DET categories.

### Mean absolute percentage error (MAPE)

The MAPE is the average of the four absolute relative errors.

```text
MAPE = 100 / 4 × sum(|N_reproduction - N_article| / N_article)
```

Each category has the same weight.

### Weighted global count error

The global error is the sum of absolute count differences
divided by the total number of published DET occurrences.

```text
Global error = 100 × sum(|N_reproduction - N_article|)
                   / sum(N_article)
```

Larger categories contribute more to this metric.

The additional intersections between infection stages are
not included in either error calculation.

### Transcript identity comparison

Count agreement does not guarantee that the same transcripts
have been identified.

We therefore compared the transcript identifiers using Jaccard
similarity, precision, recall and F1-score.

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

- Common occurrences: 3005
- Missing occurrences: 12
- Additional occurrences: 17

These metrics were successfully recalculated on a new IFB
virtual machine using the saved result files.

## 14. Regenerating the quantitative analysis

The quantitative validation script generates the comparison
metrics and plots without rerunning the complete RNA-seq workflow.

The validation files are available on the dedicated
`firdaous-quantitative-plots` branch, once published.

```bash
git fetch origin
git switch firdaous-quantitative-plots

cd reproduction_results/pipeline2/validation

python3 -m venv .venv
source .venv/bin/activate

pip install -r requirements.txt
python quantitative_analysis.py
```

Generated files:

```text
quantitative_validation.pdf
quantitative_validation.png
error_comparison.tsv
identity_metrics.tsv
```

The EXP05 metrics are recalculated from the actual transcript tables.

The Salmon parameter test counts and previous experiment counts
are taken from the recorded experimental results.

This procedure reproduces the quantitative validation of the saved
results, not the complete analysis from FASTQ files.

## 15. Additional scripts and results

- [Independent experimental scripts](https://github.com/firdaouseloua/Reprohackathon/tree/firdaous-pipeline2-reproduction)
- [EXP05 results and documentation](reproduction_results/pipeline2/)
- [Pipeline 1 independent reproduction](https://github.com/firdaouseloua/Reprohackathon/tree/firdaous-independent-reproduction)

The experimental scripts, result tables and plots are kept
separately from the collective Nextflow implementation.

## 16. Limitations

Several methodological details were missing or ambiguous
in the original articles.

For Pipeline 1, differences in gene counts remain unexplained
for some genes.

For Pipeline 2:

- The individual effect of genomic decoys was not isolated.
- Some experimental configurations differ in several parameters.
- The exact provenance of the EXP05 reference FASTA could not
  be fully verified.
- Salmon repeatability was evaluated on one sample only.
- The impact of numerical quantification differences on
  differential expression was not evaluated.
- EXP05 is not fully integrated into the collective Nextflow workflow.

The saved results and quantitative validation scripts allow
the comparison procedure to be independently repeated.

## 17. Conclusion

This project shows that reproducing published RNA-seq results
requires more than access to the original sequencing data.

Reference sequences, software versions, quantification parameters,
normalization methods and statistical models all influence
the final results.

Nextflow and Docker provide a framework for documenting and
automating these analyses, while quantitative comparisons help
identify the remaining differences with published results.

## Authors

- Eloïse Dubois-Delaloge
- Franck Pan
- Klervi Inizan
- Firdaous Elouadi

Master 2 BIBS-IA : Université Paris-Saclay
