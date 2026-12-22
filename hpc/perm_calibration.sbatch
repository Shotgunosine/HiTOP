#!/bin/bash
# Calibration of the permutation ladder: 9 cells (3 group conditions x 3, 5, 10 items),
# 1000 replicates per cell, 1000 permutations per replicate. See hpc/HANDOFF_perm_calibration.md.
#
# 180 array tasks = 9 cells x 20 chunks of 50 replicates. A task whose output file already
# exists exits at once, so resubmitting the whole array only redoes what is missing.
# Submit from the repository root, after `mkdir -p logs`:
#     sbatch --export=ALL,SIF=/path/to/hitop-cfa.sif hpc/perm_calibration.sbatch
#
#SBATCH --job-name=hitop-permcal
#SBATCH --cpus-per-task=10
#SBATCH --threads-per-core=1
#SBATCH --constraint=e9454|e7543
#SBATCH --mem=16g
#SBATCH --time=8:00:00
#SBATCH --output=logs/permcal_%A_%a.out
#SBATCH --array=0-179%25
set -euo pipefail

REPO=${SLURM_SUBMIT_DIR:-$PWD}
SIF=${SIF:-$REPO/hitop-cfa.sif}
NREP=${NREP:-50}          # replicates per task; do not change between runs that share OUT
NPERM=${NPERM:-1000}
OUT=${OUT:-$REPO/perm_calibration_chunks}
CORES=${SLURM_CPUS_PER_TASK:-10}

CONDS=(control gp_en val_gp)
ITEMS=(3 5 10)
id=$SLURM_ARRAY_TASK_ID
cell=$((id / 20)); chunk=$((id % 20))
cond=${CONDS[$((cell % 3))]}; nitems=${ITEMS[$((cell / 3))]}
first=$((chunk * NREP + 1))
file=$OUT/${cond}_${nitems}items_chunk$(printf %02d "$chunk").csv

mkdir -p "$OUT"
if [[ -s $file ]]; then echo "$file exists, nothing to do"; exit 0; fi
echo "task $id: $cond, $nitems items, replicates $first-$((first + NREP - 1)), $NPERM permutations"

# R_LIBS* are neutralised inside the container so a personal R library cannot shadow its packages
apptainer exec --bind "$REPO":"$REPO" --bind "$OUT":"$OUT" "$SIF" bash -c '
  source /opt/hitop/activate.sh
  unset R_LIBS R_LIBS_SITE; export R_LIBS_USER=/nonexistent
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  exec Rscript "$@"' _ "$REPO/review_checks/perm_sim.R" \
  "$cond" "$nitems" "$first" "$NREP" "$NPERM" "$CORES" "$file"
