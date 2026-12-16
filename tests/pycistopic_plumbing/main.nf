nextflow.enable.dsl=2
include { PYCISTOPIC_RUN_LDA } from './modules/multiome/pycistopic_run_lda'
include { PYCISTOPIC_FINALIZE_LDA } from './modules/multiome/pycistopic_finalize_lda'
workflow {
    def merged = file("${projectDir}/merged.pkl"); merged.text = 'x'
    def topics = (params.pycistopic.topics ?: '10,20,30,40,50').split(',').collect { it.trim().toInteger() }
    PYCISTOPIC_RUN_LDA(Channel.fromList(topics), merged)
    def qc = file("${projectDir}/qc"); qc.mkdirs(); file("${projectDir}/qc/tss.bed").text = 'x'
    def bl = file("${projectDir}/bl.bed"); bl.text = 'x'
    def meta = file("${projectDir}/meta.tsv"); meta.text = 'x'
    PYCISTOPIC_FINALIZE_LDA(PYCISTOPIC_RUN_LDA.out.topic_pkl.collect(), merged, meta, qc, bl, 'mmusculus')
}
