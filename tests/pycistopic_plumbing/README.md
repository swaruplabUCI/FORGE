# pycisTopic module plumbing check (no compute)

Renders the real `PYCISTOPIC_RUN_LDA` and `PYCISTOPIC_FINALIZE_LDA` modules with stub Python scripts that only
print their arguments, to confirm the topic sweep, `--mallet-memory` (from task memory) and `--dar-regions`
reach the scripts. Copy `main.nf` next to copies of the two modules (`modules/multiome/`), add stub
`bin/run_pycistopic_run_lda_single.py` / `bin/run_pycistopic_finalize_lda.py` that print `sys.argv` and write
`Topic<n>.pkl` / `cistopic_obj.pkl` + `region_sets/`, then run with `process.executor = 'local'` and a memory
directive. Expected (2026-12-16): 128 GB -> `--mallet-memory 100G`; 64 GB -> `36G`; `mallet_memory = '50G'`
wins; no memory directive -> flag omitted (script default 100G); `--dar-regions all` unless set.

Tier resolution: `nextflow config -profile cluster -flat` on a copy of nextflow.config with
`resource_tier = '<tier>'` (the CLI `--resource_tier` is not accepted by `nextflow config`).
