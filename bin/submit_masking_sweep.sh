#!/usr/bin/env bash
# Submit a masking sweep as a SLURM job array -- one array task per
# (fraction, seed), plus optional paired-baseline tasks.
#
# Why an array rather than bin/run_masking_sweep_local.sh: that script runs the
# fits SERIALLY on one interactive node (~13 h for PBMC's nine fits). Each fit
# is an independent process by design -- the fan-out exists so the scvi-tools
# MultiVI host-RAM leak cannot accumulate across fits -- so they can run
# concurrently on different nodes. With the right-sized envelope (8 cores /
# 160 GB / 1 A30, measured peak 103 GB on PBMC) the `gpu` partition's 17 A30
# nodes take the whole sweep at once.
#
# Usage:
#   bin/submit_masking_sweep.sh <mudata.h5mu> <outdir> <cell_type_key> [n_epochs] [--with-paired-baseline]
#
# Then:  squeue -u $USER ; and on completion run the aggregator:
#   apptainer exec <sif> python bin/multivi_masking_sweep_aggregate.py \
#       --inputs <outdir>/fits --output_dir <outdir>/summary

set -euo pipefail

MUDATA=${1:?mudata .h5mu required}
OUTDIR=${2:?output dir required}
CT_KEY=${3:?cell_type_key required}
N_EPOCHS=${4:-200}
WITH_PAIRED=${5:-}

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
APPTAINER=${APPTAINER_BIN:-/opt/apps/apptainer/1.4.5/bin/apptainer}
SIF="$REPO/singularity_cache/scgpu_extended.sif"

FRACTIONS=(0.25 0.50 0.75)
SEEDS=(42 123 456)

mkdir -p "$OUTDIR/fits" "$OUTDIR/logs" "$OUTDIR/jobs"

# Build the task table: one line per fit, read by array index.
TASKS="$OUTDIR/jobs/tasks.txt"
: > "$TASKS"
for frac in "${FRACTIONS[@]}"; do
  for seed in "${SEEDS[@]}"; do
    echo "sweep $frac $seed" >> "$TASKS"
  done
done
if [[ "$WITH_PAIRED" == "--with-paired-baseline" ]]; then
  # The x=0 anchor. eval_subset_fraction 0.75 matches the cell SET of the
  # most-masked condition, so x=0 and x=0.75 differ only in the training
  # manipulation rather than also in which cells were scored.
  for seed in "${SEEDS[@]}"; do
    echo "paired 0.75 $seed" >> "$TASKS"
  done
fi
N_TASKS=$(wc -l < "$TASKS")

cat > "$OUTDIR/jobs/sweep.sbatch" <<SBATCH
#!/usr/bin/env bash
#SBATCH --job-name=h2_masking
#SBATCH --account=vswarup_lab_gpu
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --array=1-${N_TASKS}
#SBATCH --output=${OUTDIR}/logs/task_%a.log
#SBATCH --error=${OUTDIR}/logs/task_%a.log

set -euo pipefail
read -r MODE FRAC SEED <<< "\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" ${TASKS})"
echo "task \${SLURM_ARRAY_TASK_ID}: mode=\$MODE frac=\$FRAC seed=\$SEED"
echo "node=\$(hostname) cpus=\${SLURM_CPUS_PER_TASK} gpu=\$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)"
echo "loadavg at start: \$(cat /proc/loadavg)"

if [[ "\$MODE" == "sweep" ]]; then
  SCRIPT=bin/multivi_masking_sweep_one.py
  EXTRA="--fraction \$FRAC"
else
  SCRIPT=bin/multivi_paired_baseline.py
  EXTRA="--eval_subset_fraction \$FRAC"
fi

# SLURM_CPUS_PER_TASK is exported into the container so the scripts pin their
# thread pools to the cgroup. Oversubscribing has been measured at a 41x
# slowdown in this benchmark and it starves co-tenants on a shared GPU node.
${APPTAINER} exec --nv --no-mount /dfs6b \\
  --env SLURM_CPUS_PER_TASK=\${SLURM_CPUS_PER_TASK} \\
  -B /dfs7/swaruplab/lesolano:/dfs7/swaruplab/lesolano \\
  ${SIF} python ${REPO}/\${SCRIPT} \\
    --mudata ${MUDATA} \\
    --output_dir ${OUTDIR}/fits \\
    \${EXTRA} --seed \$SEED \\
    --n_epochs ${N_EPOCHS} \\
    --cell_type_key ${CT_KEY}

echo "loadavg at end: \$(cat /proc/loadavg)"
SBATCH

echo "=== masking sweep array ==="
echo "  mudata    : $MUDATA"
echo "  outdir    : $OUTDIR"
echo "  epochs    : $N_EPOCHS"
echo "  tasks     : $N_TASKS  ($(grep -c '^sweep' "$TASKS") sweep, $(grep -c '^paired' "$TASKS" || true) paired-baseline)"
echo "  envelope  : gpu partition, 8 cores / 160GB / 1x A30 per task"
echo
echo "Validating with --test-only before submitting:"
sbatch --test-only "$OUTDIR/jobs/sweep.sbatch" 2>&1 | head -3
echo
echo "To submit:  sbatch $OUTDIR/jobs/sweep.sbatch"
