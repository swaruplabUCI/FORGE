#!/usr/bin/env bash
# Run a full masking sweep on ONE interactive GPU node, outside Nextflow.
#
# Each (fraction, seed) runs in a fresh python process -- the scvi-tools MultiVI
# host-RAM leak cannot accumulate across fits that way, which is the same reason
# the Nextflow module fans out one task per fit.
#
# Usage:
#   bin/run_masking_sweep_local.sh <mudata.h5mu> <outdir> <cell_type_key> [n_epochs] [fractions] [seeds]
#
# Example (PBMC, published condition first):
#   bin/run_masking_sweep_local.sh \
#       /dfs7/swaruplab/lesolano/FORGE/PBMC_Hs_10X_r5/results/multiome/mudata/integrated.h5mu \
#       /dfs7/swaruplab/lesolano/FORGE/H2_rerun/pbmc celltypist_prediction 200

set -euo pipefail

MUDATA=${1:?mudata .h5mu required}
OUTDIR=${2:?output dir required}
CT_KEY=${3:?cell_type_key required}
N_EPOCHS=${4:-200}
FRACTIONS=${5:-"0.25 0.50 0.75"}
SEEDS=${6:-"42 123 456"}

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
APPTAINER=${APPTAINER_BIN:-/opt/apps/apptainer/1.4.5/bin/apptainer}
SIF="$REPO/singularity_cache/scgpu_extended.sif"

mkdir -p "$OUTDIR/fits" "$OUTDIR/logs"

echo "=== masking sweep ==="
echo "  mudata    : $MUDATA"
echo "  outdir    : $OUTDIR"
echo "  epochs    : $N_EPOCHS"
echo "  fractions : $FRACTIONS"
echo "  seeds     : $SEEDS"
echo "  node      : $(hostname)  gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)"
echo

run_one () {
    local frac=$1 seed=$2
    local tag="frac${frac}_seed${seed}"
    local log="$OUTDIR/logs/${tag}.log"

    if [[ -f "$OUTDIR/fits/fit_${tag}_integration.json" ]]; then
        echo "  [skip] $tag already complete"
        return 0
    fi

    echo "  [run ] $tag  ($(date '+%H:%M:%S'))"
    local t0=$SECONDS
    if "$APPTAINER" exec --nv -B /dfs7/swaruplab/lesolano:/dfs7/swaruplab/lesolano \
        "$SIF" python "$REPO/bin/multivi_masking_sweep_one.py" \
            --mudata "$MUDATA" \
            --output_dir "$OUTDIR/fits" \
            --fraction "$frac" --seed "$seed" \
            --n_epochs "$N_EPOCHS" \
            --cell_type_key "$CT_KEY" \
        > "$log" 2>&1
    then
        local peak
        peak=$(grep -oE 'peak +[0-9.]+ GB' "$log" | tail -1 || true)
        echo "  [ok  ] $tag  $(( (SECONDS-t0)/60 ))m  ${peak}"
    else
        echo "  [FAIL] $tag  -- see $log"
        tail -25 "$log"
        return 1
    fi
}

for frac in $FRACTIONS; do
    for seed in $SEEDS; do
        run_one "$frac" "$seed"
    done
done

echo
echo "=== aggregating ==="
"$APPTAINER" exec -B /dfs7/swaruplab/lesolano:/dfs7/swaruplab/lesolano \
    "$SIF" python "$REPO/bin/multivi_masking_sweep_aggregate.py" \
        --inputs "$OUTDIR/fits" \
        --output_dir "$OUTDIR/summary" \
    2>&1 | tee "$OUTDIR/logs/aggregate.log"

echo
echo "=== done: $OUTDIR/summary ==="
