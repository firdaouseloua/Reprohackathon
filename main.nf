include { BUILD_TX2GENE } from './modules/tx2gene/build_tx2gene'
include { REF_GENOME_MOUSE } from './modules/ref_genome_mouse'
include { SALMON_INDEX } from './modules/salmon/salmon_index'
include { QUANTIFICATION } from './modules/salmon/quantification'
include { FASTQ } from './modules/fastq-dl/fastq'
include { FASTQC } from './modules/fastqc/fastqc'
include { FASTQC as FASTQC_TRIMMED} from './modules/fastqc/fastqc'
include { METADATA } from './modules/fastq-dl/metadata'
include { CUTADAPT } from './modules/cutadapt/cutadapt'
include { TRIMMOMATIC } from './modules/trimmomatic/trimmomatic'
include { REF_GENOME_AUREUS } from './modules/ref_genome_aureus'
include { BOWTIE_INDEX } from './modules/bowtie/bowtie_index'
include { BOWTIE_ALIGN } from './modules/bowtie/bowtie_align'
include { FEATURECOUNT } from './modules/subread/featureCount'
include { RUN_DESEQ2 } from './modules/deseq2/deseq2'
include { RUN_DESEQ1 } from './modules/deseq2/deseq1'

workflow {

    def meta_column = params.study_accession == 'PRJNA483261'? 'library_name': 'sample_description'

    METADATA()

    metadata = METADATA.out.metadata
        .splitCsv(header: true, sep: '\t', strip: true)
        .map { row ->
            row + [new_name: row[meta_column].replace(' ', '_')]
        }

    if (params.study_accession == 'PRJNA586837') {

        REF_GENOME_AUREUS()

        // One reference index for all samples
        BOWTIE_INDEX(REF_GENOME_AUREUS.out.genome)

        FASTQ(metadata)
        //FASTQC(FASTQ.out.fastq)
        //CUTADAPT(FASTQ.out.fastq)
        //FASTQC_TRIMMED(CUTADAPT.out.trimmed_reads)
        // Avoid huge intermediate SAM files
        BOWTIE_ALIGN(BOWTIE_INDEX.out.index_dir, 
                     FASTQ.out.fastq)

        FEATURECOUNT(REF_GENOME_AUREUS.out.annotation,
                     BOWTIE_ALIGN.out.bam)

        def r_script   = file("${projectDir}/modules/deseq2/deseq1.R", checkIfExists: true)
        def counts     = FEATURECOUNT.out.count_file.map { meta, sf -> sf }.collect()
        def references = REF_GENOME_AUREUS.out.annotation.mix(REF_GENOME_AUREUS.out.kegg).collect()
        def paper_gz   = file(params.paper_url)

        RUN_DESEQ1(r_script, counts, references, paper_gz)

    } else if (params.study_accession == 'PRJNA483261') {

        FASTQ(metadata)
        //FASTQC(FASTQ.out.fastq)
        //TRIMMOMATIC(FASTQ.out.fastq)
        //FASTQC_TRIMMED(TRIMMOMATIC.out.trimmed_reads)

        REF_GENOME_MOUSE()
        SALMON_INDEX(REF_GENOME_MOUSE.out.transcripts)

        QUANTIFICATION(FASTQ.out.fastq, SALMON_INDEX.out.index)
        r_script_ch = channel.fromPath("${projectDir}/modules/deseq2/deseq2.R", checkIfExists: true)
        quant_ch    = QUANTIFICATION.out.quant_file.map { meta, sf -> sf }.collect()
        RUN_DESEQ2(r_script_ch, quant_ch)

    } else {
        error "Unknown study accession: ${params.study_accession}"
    }
}
