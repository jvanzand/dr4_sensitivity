#!/bin/bash
# After the array of slurm/search.sbatch ends (submit.sh chains it with
# --dependency=afterany, so it runs even if some tasks failed): counts what finished,
# writes <OUT>/collect_report.txt, <OUT>/rerun.txt and the recovery plot (slurm/collect.py).
# Variables: MODE, OUT, COLLECT_ARGS (e.g. "--systems A B" for a smoke run).
#SBATCH --job-name=dr4collect
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=slurm/logs/%x_%j.out
set -euo pipefail

cd "${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
source slurm/env.sh
activate_env

: "${MODE:?set MODE=dr4 or synthetic}" "${OUT:?set OUT}"
read -r -a CARGS <<< "${COLLECT_ARGS:-}"
DARGS=()
[ "$MODE" = dr4 ] && DARGS=(--dr4-dir "$DR4_DIR")
[ "$MODE" = synthetic ] && DARGS=(--set "${SET:-benchmarks}")
echo "[$(date '+%F %T')] collect $MODE in $OUT"
python -I slurm/collect.py --mode "$MODE" --out "$OUT" "${DARGS[@]+"${DARGS[@]}"}" "${CARGS[@]+"${CARGS[@]}"}"
