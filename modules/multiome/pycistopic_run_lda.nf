// modules/multiome/pycistopic_run_lda.nf
//
// PYCISTOPIC_RUN_LDA — Phase 3b of the pyCisTopic fan-out pipeline.
//
// One task per topic count: loads merged_cistopic.pkl and runs MALLET LDA
// for exactly n_topics, saving Topic{n}.pkl.  All topic-count tasks run in
// parallel on separate SLURM nodes; wall-clock cost is that of the slowest
// single model rather than the sequential sum.

nextflow.enable.dsl=2

process PYCISTOPIC_RUN_LDA {
    tag "pycistopic_lda_${n_topics}"

    input:
    val  n_topics
    path merged_pkl

    output:
    path "Topic${n_topics}.pkl", emit: topic_pkl

    script:
    def n_cpu   = params.pycistopic?.n_cpu  ?: task.cpus
    def n_iter  = params.pycistopic?.n_iter ?: 500
    // MALLET's Java heap follows the tier's memory, leaving max(28 GB, 20%) for Python and the merged object:
    // 128 GB (small/medium) -> 100G, the old fixed value. Without task.memory the script default (100G) applies.
    def mem_gb  = task.memory ? task.memory.toGiga() as long : 0
    def heap_gb = mem_gb ? mem_gb - Math.max(28L, (long) (mem_gb * 0.2)) : 0
    def heap    = params.pycistopic?.mallet_memory ?: (heap_gb > 0 ? "${heap_gb}G" : '')
    def heap_flag = heap ? "--mallet-memory ${heap}" : ''
    """
    set -euo pipefail
    echo "=== PYCISTOPIC_RUN_LDA n_topics=${n_topics} (task memory ${task.memory}, MALLET heap ${heap ?: 'script default'}) ==="

    python ${projectDir}/bin/run_pycistopic_run_lda_single.py \\
        --merged-pkl  '${merged_pkl}' \\
        --n-topics    ${n_topics} \\
        --n-cpu       ${n_cpu} \\
        --n-iter      ${n_iter} \\
        ${heap_flag} \\
        --outdir      .

    echo "=== done ==="
    ls -lh Topic${n_topics}.pkl
    """
}
