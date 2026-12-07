process REF_GENOME_MOUSE {

    tag "Mus musculus - Ensembl Release 100"
    container 'ottarein/general:0.1'
    cpus 1
    publishDir "${params.outdir}/reference_files", mode: 'copy'

    output:
    path "mouse_transcripts.fa.gz", emit: transcripts

    script:
    """
    curl -fL --retry 3 \\
        "http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.transcripts.fa.gz" \\
        -o mouse_transcripts.fa.gz

    gunzip -t mouse_transcripts.fa.gz
    test -s mouse_transcripts.fa.gz
    """
}