process RUN_DESEQ1 {
    container 'ottarein/deseq2:1.16.1'
    publishDir "${params.outdir}/deseq2", mode: 'copy'

    input:
    path r_script
    path 'quantification/*'

    output:
    path 'DET_d11.tsv'
    path 'DET_d33.tsv'
    path 'Venn_Fig2B.png'

    script:
    """
    Rscript ${r_script}
    """
}