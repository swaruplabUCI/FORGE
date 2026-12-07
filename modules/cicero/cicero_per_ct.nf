// modules/cicero/cicero_per_ct.nf
//
// Per-CT × condition Cicero pipeline.
// Runs Cicero once per (cell_type_v2, condition) stratum, producing independent
// co-accessibility models for each cell population under each condition.
//
// Strata are defined by ct_annotation.csv (bin/build_ct_annotation_v2.py):
//   any obs column (--cell-type-col) × condition. CTs below the abundance
//   floor or in --exclude-labels are marked 'EXCLUDED' in the CSV and never
//   reach this module (filtered in the main workflow strata_ch).
//
// Per-stratum floor: params.cicero_per_ct.min_cells_per_stratum (default 250).
// Strata with fewer than min_cells_per_stratum cells per (CT, condition) pair
// exit 77 → errorStrategy ignore → cleanly skipped without pipeline failure.
//
// Cell-count matching (opt-in, params.cicero_per_ct.match_cell_counts):
//   Cicero builds more co-accessibility links from more cells, so when one
//   condition arm of a cell type is much larger than the other, the larger arm
//   reports more links for a reason that is not biological. When enabled, every
//   arm of a cell type is downsampled to N = min(arm sizes) before Cicero sees
//   it. CICERO_MATCH_PLAN always runs and always reports the imbalance; only
//   the downsampling itself is gated. match_depth adds a second, separable
//   correction: rank-matched per-cell fragment thinning (two triplet passes).
//
// Processes:
//   CICERO_MATCH_PLAN            — arm sizes, imbalance report, matching plan
//   CICERO_TRIPLETS_PER_CT       — subset h5ad → triplets TSV.gz
//   CICERO_TRIPLETS_CELLMATCH_PER_CT — depth matching's pass 1 (unpublished)
//   CICERO_DEPTH_TARGETS_PER_CT  — rank-matched per-cell depth targets (opt-in)
//   CICERO_ESTIMATE_DP_PER_CT    — build shared CDS + estimate distance parameter
//   CICERO_FULL_CHROM_PER_CT     — per-chromosome Cicero models (fan-out)
//   CICERO_JOIN_PER_CT           — rbind chrom connections → final outputs
//   CICERO_FULL_PER_CT           — legacy monolithic runner (retained for reference)


// ---------------------------------------------------------------------------
// Phase 1 — Build cell × peak triplets for one (cell_type, condition) stratum
// ---------------------------------------------------------------------------

process CICERO_MATCH_PLAN {
    label 'process_small'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/cicero/per_ct", mode: 'copy'

    input:
    path annotation_csv    // ct_annotation_v2.csv

    output:
    path "cicero_match_plan.tsv", emit: plan

    script:
    def apply_match = params.cicero_per_ct?.match_cell_counts == true
    def min_cells   = params.cicero_per_ct?.min_cells_per_stratum ?: 250
    def warn_ratio  = params.cicero_per_ct?.warn_imbalance_ratio  ?: 2.0
    // Accept either a Groovy list (the documented form) or a comma string.
    def as_csv      = { v -> v == null ? '' : (v instanceof List ? v.join(',') : v.toString()) }
    def run_cts     = as_csv(params.cicero_per_ct?.cell_types)
    def match_cts   = as_csv(params.cicero_per_ct?.match_cell_types)
    """
    cicero_match_plan.py \\
        --annotation-csv        "${annotation_csv}" \\
        --out                   "cicero_match_plan.tsv" \\
        --min-cells-per-stratum ${min_cells} \\
        --warn-ratio            ${warn_ratio} \\
        ${run_cts   ? "--cell-types \"${run_cts}\""             : ""} \\
        ${match_cts ? "--match-cell-types \"${match_cts}\""     : ""} \\
        ${apply_match ? "--apply-cell-matching" : ""}
    """
}


// One triplets invocation, shared by both passes. Kept as a module-level
// function because the two passes differ ONLY in whether they publish, and a
// dynamic `publishDir enabled:` closure evaluates false under Nextflow 25.10 —
// it publishes nothing at all, silently. The distinction is carried by two
// processes instead.
def cicero_triplets_cmd(cell_type, condition, n_target, depth_targets,
                        peak_matrix, annotation_csv) {
    def ct_safe   = cell_type.replaceAll(/\s+/, '_').replaceAll('/', '-')
    def min_cells = params.cicero_per_ct?.min_cells_per_stratum ?: 250
    def seed      = params.cicero_per_ct?.match_seed ?: 1000
    def n_keep    = (n_target ?: 0) as int
    // --min-cells is applied AFTER downsampling inside the script: a stratum can
    // clear the floor on its full count and drop below it once matched.
    def match_arg = n_keep > 0 ? "--downsample-cells-to ${n_keep} --downsample-seed ${seed}" : ""
    def depth_arg = depth_targets.name != 'NO_FILE' ? "--depth-targets \"${depth_targets}\"" : ""
    """
    make_cicero_triplets_per_ct.py \\
        --peak-matrix    "${peak_matrix}" \\
        --annotation-csv "${annotation_csv}" \\
        --cell-type      "${cell_type}" \\
        --condition      "${condition}" \\
        --min-cells      ${min_cells} \\
        ${match_arg} \\
        ${depth_arg} \\
        --emit-cell-depths "cicero_cell_depths_${ct_safe}_${condition}.tsv" \\
        --emit-stats       "cicero_triplets_stats_${ct_safe}_${condition}.tsv" \\
        --out              "cicero_triplets_${ct_safe}_${condition}.tsv.gz"
    """
}


process CICERO_TRIPLETS_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}_${condition}" }
    label 'process_medium'
    errorStrategy { task.exitStatus == 77 ? 'ignore' : 'terminate' }
    publishDir "${params.outdir}/cicero/per_ct/${cell_type.replaceAll(/\s+/, '_').replaceAll('/', '-')}/${condition}", mode: 'copy'

    input:
    path  peak_matrix      // peak_matrix_annotated.h5ad (full dataset; broadcast value)
    path  annotation_csv   // ct_annotation_v2.csv  (barcode, condition, cell_type_v2)
    tuple val(cell_type),
          val(condition),
          val(n_target),       // cells to keep; 0 = no downsampling
          path(depth_targets)  // per-cell fragment targets, or NO_FILE

    output:
    tuple val(cell_type), val(condition),
          path("cicero_triplets_*.tsv.gz"), emit: triplets
    tuple val(cell_type), val(condition),
          path("cicero_cell_depths_*.tsv"), emit: depths
    path "cicero_triplets_stats_*.tsv",     emit: stats

    script:
    cicero_triplets_cmd(cell_type, condition, n_target, depth_targets,
                        peak_matrix, annotation_csv)
}


// ---------------------------------------------------------------------------
// Phase 1a — Cell-matched triplets whose ONLY job is to report per-cell depth
//            for rank matching. Identical to CICERO_TRIPLETS_PER_CT except that
//            it publishes nothing: its triplets are superseded by the
//            depth-matched pass, and publishing both under one filename would
//            silently overwrite.
// ---------------------------------------------------------------------------

process CICERO_TRIPLETS_CELLMATCH_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}_${condition}" }
    label 'process_medium'
    errorStrategy { task.exitStatus == 77 ? 'ignore' : 'terminate' }

    input:
    path  peak_matrix
    path  annotation_csv
    tuple val(cell_type), val(condition), val(n_target), path(depth_targets)

    output:
    tuple val(cell_type), val(condition),
          path("cicero_triplets_*.tsv.gz"), emit: triplets
    tuple val(cell_type), val(condition),
          path("cicero_cell_depths_*.tsv"), emit: depths
    path "cicero_triplets_stats_*.tsv",     emit: stats

    script:
    cicero_triplets_cmd(cell_type, condition, n_target, depth_targets,
                        peak_matrix, annotation_csv)
}


// ---------------------------------------------------------------------------
// Phase 1b — Rank-matched per-cell coverage targets (opt-in, match_depth)
//            Needs BOTH arms of a cell type at once, so it sits between the
//            two triplet passes rather than inside either.
// ---------------------------------------------------------------------------

process CICERO_DEPTH_TARGETS_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}" }
    label 'process_small'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/cicero/per_ct", mode: 'copy', pattern: "depth_match_*.tsv"

    input:
    tuple val(cell_type), val(conditions), path(depths)  // exactly two arms

    output:
    tuple val(cell_type), path("depth_targets_*.tsv"), emit: targets
    path "depth_match_*.tsv",                          emit: summary

    script:
    def ct_safe = cell_type.replaceAll(/\s+/, '_').replaceAll('/', '-')
    def (a, b)  = [conditions[0], conditions[1]]
    """
    cicero_depth_targets.py \\
        --depths-a "${depths[0]}" --label-a "${a}" --out-a "depth_targets_${a}.tsv" \\
        --depths-b "${depths[1]}" --label-b "${b}" --out-b "depth_targets_${b}.tsv" \\
        --summary  "depth_match_${ct_safe}.tsv" \\
        --cell-type "${cell_type}" \\
        --seed ${params.cicero_per_ct?.match_seed ?: 1000}
    """
}


// ---------------------------------------------------------------------------
// Phase 2a — Build shared CDS + estimate global distance_parameter
//            (one per (cell_type, condition) stratum)
// ---------------------------------------------------------------------------

process CICERO_ESTIMATE_DP_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}_${condition}" }
    label 'process_medium'
    errorStrategy 'terminate'

    input:
    tuple val(cell_type), val(condition), path(triplets)

    output:
    tuple val(cell_type), val(condition),
          path("distance_parameter.txt"),
          path("cicero_cds_shared.rds"),
          path("gene_annotation.rds"),
          path("input_cds_ordered.rds"),
          emit: all_out
    path "cds_summary.txt", optional: true
    path "umap_*.pdf",      optional: true

    script:
    """
    export HOME=/tmp/container_home
    mkdir -p /tmp/container_home
    export R_LIBS_USER=""
    cicero_estimate_dp.R \\
      --triplets "${triplets}" \\
      --outdir "." \\
      --num_dim ${params.cicero.num_dim} \\
      --sample_num ${params.cicero.sample_num} \\
      --window_bp 500000 \\
      --distance_constraint 250000 \\
      ${params.cicero.use_partition ? "--use_partition" : ""}
    """
}


// ---------------------------------------------------------------------------
// Phase 2a' — One distance parameter per MATCHED cell type (opt-in)
//
// estimate_distance_parameter() samples windows unseeded, so each arm draws its
// own value; on matched arms that re-introduces an arm-level asymmetry made
// purely of sampling noise, landing on the readout matching exists to clean up.
// Measured on Immune: WT/TG dp ratio 1.144 vs 1.008 across two runs over
// byte-identical triplets, moving tg_gain_fraction 0.4413 -> 0.4177.
//
// Only matched cell types take this path; unmatched ones keep their own per-arm
// estimate, since nothing has equalised their arms.
// ---------------------------------------------------------------------------

process CICERO_SHARED_DP_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}" }
    label 'process_small'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/cicero/per_ct", mode: 'copy', pattern: "shared_distance_parameter_*.tsv"

    input:
    // Every arm's file is called distance_parameter.txt, so they must be staged
    // into separate directories or they collide.
    tuple val(cell_type), val(conditions),
          path(dp_files, stageAs: 'arm_*/distance_parameter.txt')

    output:
    tuple val(cell_type), path("distance_parameter_shared.txt"), emit: dp
    path "shared_distance_parameter_*.tsv",                      emit: summary

    script:
    def ct_safe = cell_type.replaceAll(/\s+/, '_').replaceAll('/', '-')
    def labels  = conditions.join(',')
    """
    cicero_shared_dp.py \\
        --cell-type "${cell_type}" \\
        --labels    "${labels}" \\
        --dp-files  ${dp_files} \\
        --out       "distance_parameter_shared.txt" \\
        --summary   "shared_distance_parameter_${ct_safe}.tsv"
    """
}


// ---------------------------------------------------------------------------
// Phase 2b — Per-chromosome Cicero model, fanned out across all chromosomes
//            (one task per (cell_type, condition, chrom))
// ---------------------------------------------------------------------------

process CICERO_FULL_CHROM_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}_${condition}_${chrom}" }
    label 'process_medium'
    errorStrategy 'terminate'

    input:
    tuple val(cell_type), val(condition), val(chrom),
          path(cicero_cds_rds), path(gene_ann_rds), path(dp_file)

    output:
    tuple val(cell_type), val(condition),
          val(chrom), path("conns_${chrom}.tsv.gz"),
          emit: chrom_conns

    script:
    """
    export HOME=/tmp/container_home
    mkdir -p /tmp/container_home
    export R_LIBS_USER=""
    DP=\$(cat ${dp_file})
    cicero_full_chrom.R \\
      --chrom "${chrom}" \\
      --cicero_cds "${cicero_cds_rds}" \\
      --gene_annotation "${gene_ann_rds}" \\
      --dp "\${DP}" \\
      --window_bp 500000 \\
      --outdir "."
    """
}


// ---------------------------------------------------------------------------
// Phase 2c — Collect per-chromosome connections, run CCAN, write final outputs
//            publishDir mirrors the monolithic CICERO_FULL_PER_CT layout
// ---------------------------------------------------------------------------

process CICERO_JOIN_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}_${condition}" }
    label 'process_medium'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/cicero/per_ct/${cell_type.replaceAll(/\s+/, '_').replaceAll('/', '-')}/${condition}", mode: 'copy'

    input:
    tuple val(cell_type), val(condition),
          path(chrom_conns),   // staged list of conns_chr*.tsv.gz
          path(ordered_cds)
    val   gtf_path

    output:
    tuple val(cell_type), val(condition),
          path("cicero_connections.tsv.gz"),  emit: connections
    path "CCAN_assignments.tsv.gz",           emit: ccan
    path "input_cds_ordered.rds",             emit: cds
    path "*.pdf",                             emit: plots, optional: true

    script:
    """
    export HOME=/tmp/container_home
    mkdir -p /tmp/container_home
    export R_LIBS_USER=""
    if [ "${ordered_cds}" != "input_cds_ordered.rds" ]; then
        cp -L "${ordered_cds}" "input_cds_ordered.rds"
    fi
    cicero_join.R \\
      --conns_glob "conns_*.tsv.gz" \\
      --cds "input_cds_ordered.rds" \\
      --gtf "${gtf_path}" \\
      --connections_cutoff ${params.cicero.connections_cutoff} \\
      --ccan_min_coaccess ${params.cicero.ccan_min_coaccess} \\
      --outdir "."
    """
}


// ---------------------------------------------------------------------------
// Phase 2 (legacy) — Monolithic Cicero runner; superseded by the three-step
//                    fan-out above; retained here for reference only.
// ---------------------------------------------------------------------------

process CICERO_FULL_PER_CT {
    tag { "${cell_type.replaceAll(' ', '_')}_${condition}" }
    label 'process_high'
    errorStrategy { task.exitStatus in [137, 143] ? 'retry' : 'terminate' }
    maxRetries 1
    publishDir "${params.outdir}/cicero/per_ct/${cell_type.replaceAll(/\s+/, '_').replaceAll('/', '-')}/${condition}", mode: 'copy'

    input:
    tuple val(cell_type), val(condition), path(triplets)
    val   gtf_path
    val   sample_num

    output:
    tuple val(cell_type), val(condition),
          path("cicero_connections.tsv.gz"),  emit: connections
    path  "CCAN_assignments.tsv.gz",          emit: ccan
    path  "input_cds_ordered.rds",            emit: cds
    path  "*.pdf",                            emit: plots, optional: true

    script:
    """
    export HOME=/tmp/container_home
    mkdir -p /tmp/container_home
    export R_LIBS_USER=""
    run_cicero_full.R \\
        --triplets "${triplets}" \\
        --outdir   "." \\
        --gtf      "${gtf_path}" \\
        --num_dim            ${params.cicero.num_dim} \\
        --sample_num         ${sample_num} \\
        --connections_cutoff ${params.cicero.connections_cutoff} \\
        --ccan_min_coaccess  ${params.cicero.ccan_min_coaccess} \\
        ${params.cicero.use_partition ? "--use_partition" : ""}
    """
}
