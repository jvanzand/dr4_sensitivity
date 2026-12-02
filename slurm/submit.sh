#!/bin/bash
# Submit a blind-search run to Slurm: the array (slurm/search.sbatch) and, after it,
# the collect job (slurm/collect.sbatch). Run from the repository root on the login node.
#
#   slurm/submit.sh dr4|synthetic|census [--smoke] [--dry-run] [--out DIR]
#
#   dr4        all fit-set systems with an epoch file in $DR4_DIR, $NTASKS_DR4 tasks
#   synthetic  all benchmark datasets of synthetic/benchmarks.toml, $NTASKS_SYNTHETIC tasks
#   census     the census set: every census host with a recoverable companion, 5 seeds,
#              truths from the census orbits (synthetic/census_synthetic.py; benchmark.py
#              --set census), $NTASKS_CENSUS tasks, wall time $TIME_CENSUS
#   --smoke    a small test first: 2 tasks, M = 10, max_companions = 1, short partition;
#              dr4: Gaia-4 and HD 114762 from the pre-release files (copied into
#              <OUT>/dr4_input/ under their source_ids); synthetic: TOI-1736 (5 seeds);
#              census: HD 17155 (5 seeds)
#   --systems A,B,...  synthetic/census only: just these systems (benchmark.py names),
#              full search settings (a test subset); the array shrinks to one task per system
#   --dry-run  print the sbatch commands, submit nothing
#   --out DIR  results folder (default $RESULTS_ROOT/<mode>[_smoke]_<date>)
# At most $MAXRUN tasks run at once (slurm/env.sh; default 8 = half of Sirius); MAXRUN=0 slurm/submit.sh ... lifts the cap.
# Settings (account, partitions, CPUs, memory, time, paths): slurm/env.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/env.sh

MODE="${1:?usage: slurm/submit.sh dr4|synthetic|census [--smoke] [--dry-run] [--out DIR]}"; shift
SMOKE=0; DRY=0; OUT=""; SYSTEMS=""
while [ $# -gt 0 ]; do
  case "$1" in
    --smoke) SMOKE=1 ;;
    --systems) SYSTEMS="$2"; shift ;;
    --dry-run) DRY=1 ;;
    --out) OUT="$2"; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done
case "$MODE" in dr4|synthetic|census) ;; *) echo "MODE must be dr4, synthetic or census" >&2; exit 2 ;; esac

TAG="$MODE$([ $SMOKE = 1 ] && echo _smoke)$([ -n "$SYSTEMS" ] && echo _subset)_$(date +%Y%m%d_%H%M)"
OUT="${OUT:-$RESULTS_ROOT/$TAG}"
EXTRA_ARGS=""; COLLECT_ARGS=""
PART="$PARTITION"; WALL="$TIME"
# census = synthetic/benchmark.py on the census set: the array runs MODE=synthetic with SET=census
SET=benchmarks; JOBMODE="$MODE"
case "$MODE" in
  dr4) NTASKS="$NTASKS_DR4" ;;
  synthetic) NTASKS="$NTASKS_SYNTHETIC" ;;
  census) NTASKS="$NTASKS_CENSUS"; WALL="$TIME_CENSUS"; SET=census; JOBMODE=synthetic ;;
esac
if [ -n "$SYSTEMS" ]; then
  [ "$MODE" = dr4 ] && { echo "--systems is for synthetic/census (dr4: use validation/dr4_search.py --systems)" >&2; exit 2; }
  [ $SMOKE = 1 ] && { echo "--systems and --smoke do not combine" >&2; exit 2; }
  EXTRA_ARGS="--system $SYSTEMS"; COLLECT_ARGS="--system $SYSTEMS"
  N=$(echo "$SYSTEMS" | tr ',' '\n' | grep -c .)
  [ "$N" -lt "$NTASKS" ] && NTASKS="$N"
fi
if [ $SMOKE = 1 ]; then
  NTASKS=2; PART="$PARTITION_SMOKE"; WALL="$TIME_SMOKE"
  if [ "$MODE" = dr4 ]; then
    DR4_DIR="$OUT/dr4_input"
    EXTRA_ARGS="--M 10 --max-companions 1 --systems 1457486023639239296 3937211745905473024"
    COLLECT_ARGS="--systems 1457486023639239296 3937211745905473024"
    if [ $DRY = 0 ]; then
      mkdir -p "$DR4_DIR"
      cp data_conversion/GaiaDR4_data_Gaia4.csv "$DR4_DIR/1457486023639239296.csv"
      cp data_conversion/GaiaDR4_data_HD114762.csv "$DR4_DIR/3937211745905473024.csv"
    fi
  elif [ "$MODE" = census ]; then
    EXTRA_ARGS="--M 10 --max-companions 1 --system HD17155"
    COLLECT_ARGS="--system HD17155"
  else
    EXTRA_ARGS="--M 10 --max-companions 1 --system TOI1736"
    COLLECT_ARGS="--system TOI1736"
  fi
fi
export DR4_DIR
# The argument strings go through the environment (--export=ALL), not the --export list:
# sbatch splits that list at commas, which would cut "--system A,B,C" after A.
export EXTRA_ARGS COLLECT_ARGS

SB=(sbatch --parsable)
[ -n "$SLURM_ACCT" ] && SB+=(--account="$SLURM_ACCT")
[ -n "$PART" ] && SB+=(--partition="$PART")
THROTTLE=""; [ "${MAXRUN:-0}" -gt 0 ] && [ "$MAXRUN" -lt "$NTASKS" ] && THROTTLE="%$MAXRUN"
ARRAY=("${SB[@]}" --array=0-$((NTASKS - 1))$THROTTLE --cpus-per-task="$CPUS" --mem="$MEM" --time="$WALL"
       --job-name="s_$TAG" --export=ALL,MODE="$JOBMODE",SET="$SET",OUT="$OUT",NTASKS="$NTASKS",DR4_DIR="$DR4_DIR"
       slurm/search.sbatch)
COLLECT=("${SB[@]}" --job-name="c_$TAG" --export=ALL,MODE="$JOBMODE",SET="$SET",OUT="$OUT",DR4_DIR="$DR4_DIR")

AT_ONCE="${THROTTLE#%}"; AT_ONCE="${AT_ONCE:-all}"
echo "run $TAG: $NTASKS tasks x $CPUS CPUs (at most $AT_ONCE at once), $MEM, $WALL, partition '${PART:-default}' -> $OUT"
echo "  search args: ${EXTRA_ARGS:-none}; collect args: ${COLLECT_ARGS:-none}"
if [ $DRY = 1 ]; then
  printf '%q ' "${ARRAY[@]}"; echo
  printf '%q ' "${COLLECT[@]}" --dependency=afterany:'<array job id>' slurm/collect.sbatch; echo
  exit 0
fi
mkdir -p slurm/logs "$OUT"
JID=$("${ARRAY[@]}")
CID=$("${COLLECT[@]}" --dependency=afterany:"$JID" slurm/collect.sbatch)
echo "array job $JID, collect job $CID; logs in slurm/logs/; report: $OUT/collect_report.txt"
