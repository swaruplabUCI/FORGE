// modules/multiome/pycistopic_phase1_publish.nf
nextflow.enable.dsl=2

// Publishes the pycisTopic Phase-1 files that PYCISTOPIC_PHASE1 / PYCISTOPIC_ATAC_PREPARE
// cannot publish themselves.
//
// Why a separate process: those processes declare the whole `phase1_out` directory as an
// output. In Nextflow (verified on 25.10.0), when a directory is itself a declared output,
// no file nested inside it is published, whatever the publishDir pattern says. So r6 left
// results/pycistopic/{phase1,bigwigs}/ empty.
//
// Copying the files inside the Phase-1 script would change that task's hash, and every
// -resume would then re-run Phase 1 and all of pycisTopic/SCENIC+ downstream. This process
// takes the already-emitted files as inputs instead, so on -resume Phase 1 stays cached and
// only this copy step runs. Output layout matches r5:
//   results/pycistopic/phase1/{group_list.tsv,consensus_regions.bed}
//   results/pycistopic/bigwigs/consensus_peak_calling/pseudobulk_bw_files/*.bw
process PYCISTOPIC_PHASE1_PUBLISH {
    label 'process_small'
    tag "pycistopic_phase1_publish"
    executor 'local'

    publishDir "${params.outdir}/pycistopic/phase1", mode: 'copy', overwrite: true,
        pattern: "{group_list.tsv,consensus_regions.bed}"
    publishDir "${params.outdir}/pycistopic/bigwigs/consensus_peak_calling/pseudobulk_bw_files",
        mode: 'copy', overwrite: true, pattern: "*.bw"

    input:
    path group_list
    path consensus_bed
    path bigwigs

    output:
    path "group_list.tsv",        includeInputs: true
    path "consensus_regions.bed", includeInputs: true, optional: true
    path "*.bw",                  includeInputs: true, optional: true

    script:
    """
    echo "publishing \$(ls *.bw 2>/dev/null | wc -l) bigwigs + group_list.tsv + consensus_regions.bed"
    """
}
