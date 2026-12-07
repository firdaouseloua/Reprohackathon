process RUN_DESEQ2 {
    container 'ottarein/deseq2:1.26.0'
    publishDir "${params.outdir}/deseq2", mode: 'copy'

    input:
    path r_script
    path 'quantification/*'

    output:
    path 'DET_d11.tsv'
    path 'DET_d33.tsv'
    path 'Venn_Fig2B_global.png'   
    path 'Venn_Fig2B_separe.png'

    script:
    """
    Rscript ${r_script}
    """
}