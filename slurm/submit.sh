#!/bin/bash
# Submit a blind-search run to Slurm: the array (slurm/search.sbatch) and, after it,
# the collect job (slurm/collect.sbatch). Run from the repository root on the login node.
#
#   slurm/submit.sh dr4|synthetic [--smoke] [--dry-run] [--out DIR]
#
#   dr4        all fit-set systems with an epoch file in $DR4_DIR, $NTASKS_DR4 tasks
#   synthetic  all benchmark datasets of synthetic/benchmarks.toml, $NTASKS_SYNTHETIC tasks
#   --smoke    a small test first: 2 tasks, M = 10, max_companions = 1, short partition;
#              dr4: Gaia-4 and HD 114762 from the pre-release files (copied into
#              <OUT>/dr4_input/ under their source_ids); synthetic: TOI-1736 (5 seeds)
#   --dry-run  print the sbatch commands, submit nothing
#   --out DIR  results folder (default $RESULTS_ROOT/<mode>[_smoke]_<date>)
# Settings (account, partitions, CPUs, memory, time, paths): slurm/env.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/env.sh

MODE="${1:?usage: slurm/submit.sh dr4|synthetic [--smoke] [--dry-run] [--out DIR]}"; shift
SMOKE=0; DRY=0; OUT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --smoke) SMOKE=1 ;;
    --dry-run) DRY=1 ;;
    --out) OUT="$2"; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done
case "$MODE" in dr4|synthetic) ;; *) echo "MODE must be dr4 or synthetic" >&2; exit 2 ;; esac

TAG="$MODE$([ $SMOKE = 1 ] && echo _smoke)_$(date +%Y%m%d_%H%M)"
OUT="${OUT:-$RESULTS_ROOT/$TAG}"
EXTRA_ARGS=""; COLLECT_ARGS=""
PART="$PARTITION"; WALL="$TIME"
if [ "$MODE" = dr4 ]; then NTASKS="$NTASKS_DR4"; else NTASKS="$NTASKS_SYNTHETIC"; fi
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
  else
    EXTRA_ARGS="--M 10 --max-companions 1 --system TOI1736"
    COLLECT_ARGS="--system TOI1736"
  fi
fi
export DR4_DIR

SB=(sbatch --parsable)
[ -n "$SLURM_ACCT" ] && SB+=(--account="$SLURM_ACCT")
[ -n "$PART" ] && SB+=(--partition="$PART")
ARRAY=("${SB[@]}" --array=0-$((NTASKS - 1)) --cpus-per-task="$CPUS" --mem="$MEM" --time="$WALL"
       --job-name="s_$TAG" --export=ALL,MODE="$MODE",OUT="$OUT",NTASKS="$NTASKS",DR4_DIR="$DR4_DIR",EXTRA_ARGS="$EXTRA_ARGS"
       slurm/search.sbatch)
COLLECT=("${SB[@]}" --job-name="c_$TAG" --export=ALL,MODE="$MODE",OUT="$OUT",DR4_DIR="$DR4_DIR",COLLECT_ARGS="$COLLECT_ARGS")

echo "run $TAG: $NTASKS tasks x $CPUS CPUs, $MEM, $WALL, partition '${PART:-default}' -> $OUT"
if [ $DRY = 1 ]; then
  printf '%q ' "${ARRAY[@]}"; echo
  printf '%q ' "${COLLECT[@]}" --dependency=afterany:'<array job id>' slurm/collect.sbatch; echo
  exit 0
fi
mkdir -p slurm/logs "$OUT"
JID=$("${ARRAY[@]}")
CID=$("${COLLECT[@]}" --dependency=afterany:"$JID" slurm/collect.sbatch)
echo "array job $JID, collect job $CID; logs in slurm/logs/; report: $OUT/collect_report.txt"
