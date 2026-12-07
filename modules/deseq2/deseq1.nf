process RUN_DESEQ1 {
    container 'ottarein/deseq2:1.16.1'
    publishDir "${params.outdir}/deseq2", mode: 'copy'

    input:
    path r_script
    path 'featurecount/*'
    path 'reference_files/*'
    path paper_gz, stageAs: 'paper.xls.gz'

    output:
    path 'results.tsv',  emit: results
    path '*.png', emit: plots     

    script:
    """
    gunzip -c paper.xls.gz > GSE139659_IPvsctrl.complete.xls
    Rscript ${r_script}
    """
}