#!/bin/bash
# One array task of a blind-search run. Submit with slurm/submit.sh (it sets the
# variables below and the resources); the #SBATCH lines are only defaults.
#   MODE=dr4        validation/dr4_search.py: real DR4 epochs, scored against published orbits
#   MODE=synthetic  synthetic/benchmark.py: generate the missing benchmark datasets of this
#                   task's share (needs the gaiamock scan law, the reference fits and
#                   synthetic/data/gaia_dr3_astrometry.csv), then search them
# Variables: MODE, OUT (results folder), NTASKS (array size), EXTRA_ARGS (passed on,
# e.g. "--M 10 --max-companions 1 --systems A B" for a smoke run), SET (synthetic only:
# benchmarks, census or fitset, benchmark.py --set; submit.sh census|fitset sets MODE=synthetic
# and SET=census|fitset).
#   MODE=inject     validation/inject_dr4.py --kind $KIND (real | gaiamock): completeness-map injections
# Each task skips what is already done, so a resubmitted array resumes.
#SBATCH --job-name=dr4search
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/logs/%x_%A_%a.out
set -euo pipefail

cd "${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
source slurm/env.sh
activate_env

: "${MODE:?set MODE=dr4 or synthetic}" "${OUT:?set OUT}"
TASK="${SLURM_ARRAY_TASK_ID:-0}"
NTASKS="${NTASKS:-${SLURM_ARRAY_TASK_COUNT:-1}}"
NCPU="${SLURM_CPUS_PER_TASK:-$CPUS}"
read -r -a EXTRA <<< "${EXTRA_ARGS:-}"
mkdir -p "$OUT"
echo "[$(date '+%F %T')] $MODE task $TASK/$NTASKS on $(hostname), $NCPU CPUs, code $(git describe --always --dirty 2>/dev/null || echo unknown)"
echo "python: $(command -v python)  out: $OUT  extra: ${EXTRA_ARGS:-none}"

case "$MODE" in
  dr4)
    python -I validation/dr4_search.py --dr4-dir "$DR4_DIR" --out "$OUT" \
        --task "$TASK" --ntasks "$NTASKS" --cpus "$NCPU" "${EXTRA[@]+"${EXTRA[@]}"}"
    ;;
  synthetic)
    SETARG=(--set "${SET:-benchmarks}")
    python -I synthetic/benchmark.py "${SETARG[@]}" generate --task "$TASK" --ntasks "$NTASKS" "${EXTRA[@]+"${EXTRA[@]}"}"   # ignores --M etc.
    python -I synthetic/benchmark.py "${SETARG[@]}" run --task "$TASK" --ntasks "$NTASKS" --cpus "$NCPU" \
        --resume --out "$OUT" "${EXTRA[@]+"${EXTRA[@]}"}"
    ;;
  inject)
    python -I validation/inject_dr4.py --kind "${KIND:?set KIND=real or gaiamock}" --dr4-dir "$DR4_DIR" --out "$OUT" \
        --task "$TASK" --ntasks "$NTASKS" --cpus "$NCPU" "${EXTRA[@]+"${EXTRA[@]}"}"
    ;;
  *) echo "unknown MODE '$MODE'" >&2; exit 2 ;;
esac
echo "[$(date '+%F %T')] task $TASK done"
