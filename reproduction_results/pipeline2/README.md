# Pipeline 2 - Independent reproduction results

This directory contains the final results of the independent
reproduction of Figure 2B from the article:

https://doi.org/10.3389/fmicb.2020.570903

## Selected configuration: EXP05

- Salmon 1.2.0
- Mouse transcriptome-only index, k = 31
- Already-trimmed paired-end FASTQ files
- R 3.6.1
- DESeq2 1.26.0
- tximport 1.14.2
- Independent differential expression models for D11 and D33
- Rounded Salmon estimated counts without length offsets
- Default Cook's distance and independent filtering
- No additional count pre-filtering or LFC shrinkage
- Adjusted p-value < 0.05
- Absolute log2 fold change > 1.5

## Results

| Category | Article | Reproduction |
|---|---:|---:|
| Acute upregulated | 789 | 795 |
| Acute downregulated | 147 | 150 |
| Chronic upregulated | 1908 | 1908 |
| Chronic downregulated | 173 | 169 |
| Shared upregulated | 618 | 620 |
| Shared downregulated | 6 | 5 |
| Acute UP / Chronic DOWN | 2 | 2 |
| Acute DOWN / Chronic UP | 2 | 2 |

Overall absolute count error: 0.4309%.

Mean Jaccard similarity: 98.4515%.

The overall error is below 1%, although not all individual
Venn regions satisfy this tolerance.

The Venn figure reuses the collective pipeline's visualization
implementation developed by Eloise, with the EXP05 transcript sets.

These results were obtained using an independent experimental
configuration and do not replace the collective Nextflow pipeline.

The complete sensitivity analysis and experimental scripts
are available on the branch firdaous-pipeline2-reproduction.

https://github.com/firdaouseloua/Reprohackathon/tree/firdaous-pipeline2-reproduction/experiments/pipeline2/reproduction_1pct
