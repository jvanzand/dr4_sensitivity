#!/bin/bash
# Submit a blind-search run to Slurm: the array (slurm/search.sbatch) and, after it,
# the collect job (slurm/collect.sbatch). Run from the repository root on the login node.
#
#   slurm/submit.sh dr4|synthetic|census|fitset|inject-real|inject-gaiamock [--smoke] [--systems A,B] [--no-figures] [--dry-run] [--out DIR]
#
#   dr4        all fit-set systems with an epoch file in $DR4_DIR, $NTASKS_DR4 tasks
#   synthetic  all benchmark datasets of synthetic/benchmarks.toml, $NTASKS_SYNTHETIC tasks
#   census     the census set: every census host with a recoverable companion, 5 seeds,
#              truths from the census orbits (synthetic/census_synthetic.py; benchmark.py
#              --set census), $NTASKS_CENSUS tasks
#   fitset     the synthetic twin of the real DR4 run: every fit-set system with an epoch
#              file in $DR4_DIR, 5 seeds, truths from the census orbits (benchmark.py --set
#              fitset; datasets shared with the census set), $NTASKS_FITSET tasks
#   inject-real / inject-gaiamock  completeness-map injections (validation/inject_dr4.py): 9 per
#              fit-set star in a 3x3 (log P, log S/N) grid, into the real DR4 epoch files or the
#              gaiamock no-companion files; $NTASKS_INJECT tasks; no collect job (one JSON per injection)
#   --smoke    a small test first: 2 tasks, M = 10, max_companions = 1, short partition;
#              dr4: Gaia-4 and HD 114762 from the pre-release files (copied into
#              <OUT>/dr4_input/ under their source_ids); synthetic: TOI-1736 (5 seeds);
#              census: HD 17155 (5 seeds)
#   --systems A,B,...  synthetic/census/fitset only: just these systems (benchmark.py names),
#              full search settings (a test subset); the array shrinks to one task per system
#   --no-figures  synthetic/census/fitset only: no step or summary figures (about half the time per
#              dataset); draw them later with synthetic/benchmark.py redraw
#   --dry-run  print the sbatch commands, submit nothing
# Wall time: TIME=auto (env.sh default) requests 1.5 x (datasets per task) x SEC_PER_ITEM + 10 min,
# rounded up to 5 min (at least 15 min); the count comes from slurm/count_items.py. Set
# TIME=HH:MM:SS to request a fixed time instead.
#   --out DIR  results folder (default $RESULTS_ROOT/<mode>[_smoke]_<date>)
# At most $MAXRUN tasks run at once (slurm/env.sh; default 8 = half of Sirius); MAXRUN=0 slurm/submit.sh ... lifts the cap.
# Settings (account, partitions, CPUs, memory, time, paths): slurm/env.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/env.sh

MODE="${1:?usage: slurm/submit.sh dr4|synthetic|census|fitset|inject-real|inject-gaiamock [--smoke] [--dry-run] [--out DIR]}"; shift
SMOKE=0; DRY=0; OUT=""; SYSTEMS=""; NOFIG=0
while [ $# -gt 0 ]; do
  case "$1" in
    --smoke) SMOKE=1 ;;
    --systems) SYSTEMS="$2"; shift ;;
    --dry-run) DRY=1 ;;
    --no-figures) NOFIG=1 ;;
    --out) OUT="$2"; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done
case "$MODE" in dr4|synthetic|census|fitset|inject-real|inject-gaiamock) ;; *) echo "MODE must be dr4, synthetic, census, fitset, inject-real or inject-gaiamock" >&2; exit 2 ;; esac

TAG="$MODE$([ $SMOKE = 1 ] && echo _smoke)$([ -n "$SYSTEMS" ] && echo _subset)_$(date +%Y%m%d_%H%M)"
OUT="${OUT:-$RESULTS_ROOT/$TAG}"
EXTRA_ARGS=""; COLLECT_ARGS=""
PART="$PARTITION"; WALL="$TIME"
# census = synthetic/benchmark.py on the census set: the array runs MODE=synthetic with SET=census
SET=benchmarks; JOBMODE="$MODE"; KIND=""
case "$MODE" in
  dr4) NTASKS="$NTASKS_DR4" ;;
  synthetic) NTASKS="$NTASKS_SYNTHETIC" ;;
  census) NTASKS="$NTASKS_CENSUS"; SET=census; JOBMODE=synthetic ;;
  fitset) NTASKS="$NTASKS_FITSET"; SET=fitset; JOBMODE=synthetic ;;
  inject-*) NTASKS="$NTASKS_INJECT"; JOBMODE=inject; KIND="${MODE#inject-}" ;;
esac
if [ "$JOBMODE" = inject ]; then
  [ -n "$SYSTEMS" ] && EXTRA_ARGS="--systems $(echo "$SYSTEMS" | tr ',' ' ')"
  [ $SMOKE = 1 ] && { NTASKS=2; PART="$PARTITION_SMOKE"; WALL="$TIME_SMOKE"; EXTRA_ARGS="--M 10 --max-companions 1 --systems HD45410"; }
  [ $NOFIG = 1 ] && { echo "--no-figures: inject modes draw no figures" >&2; exit 2; }
  SMOKE=0; NOFIG=0; SYSTEMS=""
fi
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
  elif [ "$MODE" = census ] || [ "$MODE" = fitset ]; then
    EXTRA_ARGS="--M 10 --max-companions 1 --system HD17155"
    COLLECT_ARGS="--system HD17155"
  else
    EXTRA_ARGS="--M 10 --max-companions 1 --system TOI1736"
    COLLECT_ARGS="--system TOI1736"
  fi
fi
if [ $NOFIG = 1 ]; then
  [ "$MODE" = dr4 ] && { echo "--no-figures is for synthetic/census/fitset (dr4 draws no figures by default)" >&2; exit 2; }
  EXTRA_ARGS="${EXTRA_ARGS:+$EXTRA_ARGS }--no-figures"
fi
## Wall time per task from the number of datasets (synthetic, census) or systems (dr4)
## that each task gets. Seconds per item, 16 CPUs (census run 2026-12-02: 7 s median and
## 10 s mean search time per dataset, 19 s per dataset with figures and I/O): synthetic
## with figures 20, without 11; dr4 12 (no figures; real data may take more steps).
if [ "$WALL" = auto ]; then
  if [ "$JOBMODE" = inject ]; then
    read -r -a IA <<< "$EXTRA_ARGS"
    CNT=(validation/inject_dr4.py --kind "$KIND" --dr4-dir "$DR4_DIR" --count "${IA[@]+"${IA[@]}"}")
    SEC="${SEC_PER_ITEM:-8}"      # fit-set synthetic run 2026-12-02: 4.5 s per search (16 CPUs); real data has known companions too
  elif [ "$MODE" = dr4 ]; then
    CARGS=(dr4 --dr4-dir "$DR4_DIR"); [ $SMOKE = 1 ] && CARGS+=(--systems 1457486023639239296 3937211745905473024)
    SEC="${SEC_PER_ITEM:-12}"
  else
    CARGS=("$MODE"); SYS_ARG=$(echo "$EXTRA_ARGS" | sed -n 's/.*--system \([^ ]*\).*/\1/p')
    [ -n "$SYS_ARG" ] && CARGS+=(--system "$SYS_ARG")
    SEC="${SEC_PER_ITEM:-$([ $NOFIG = 1 ] && echo 11 || echo 20)}"
  fi
  if [ $SMOKE = 1 ] && [ "$MODE" = dr4 ] && [ $DRY = 1 ]; then NITEMS=2
  elif [ "$JOBMODE" = inject ]; then NITEMS=$( (set +u; activate_env >/dev/null 2>&1; python -I "${CNT[@]}") )
  else NITEMS=$( (set +u; activate_env >/dev/null 2>&1; python -I slurm/count_items.py "${CARGS[@]}") ); fi
  PER=$(( (NITEMS + NTASKS - 1) / NTASKS ))
  SECS=$(( (3*PER*SEC/2 + 600 + 299) / 300 * 300 )); [ $SECS -lt 900 ] && SECS=900
  WALL=$(printf '%02d:%02d:00' $((SECS/3600)) $((SECS%3600/60)))
  echo "time request: $NITEMS items / $NTASKS tasks = up to $PER per task x ${SEC} s -> $WALL (TIME=auto)"
  [ "$NITEMS" -eq 0 ] && { echo "nothing to search (no datasets or epoch files found)" >&2; exit 2; }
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
       --job-name="s_$TAG" --export=ALL,MODE="$JOBMODE",SET="$SET",KIND="$KIND",OUT="$OUT",NTASKS="$NTASKS",DR4_DIR="$DR4_DIR"
       slurm/search.sbatch)
COLLECT=("${SB[@]}" --job-name="c_$TAG" --export=ALL,MODE="$JOBMODE",SET="$SET",OUT="$OUT",DR4_DIR="$DR4_DIR")

AT_ONCE="${THROTTLE#%}"; AT_ONCE="${AT_ONCE:-all}"
echo "run $TAG: $NTASKS tasks x $CPUS CPUs (at most $AT_ONCE at once), $MEM, $WALL, partition '${PART:-default}' -> $OUT"
echo "  search args: ${EXTRA_ARGS:-none}; collect args: ${COLLECT_ARGS:-none}"
if [ $DRY = 1 ]; then
  printf '%q ' "${ARRAY[@]}"; echo
  [ "$JOBMODE" = inject ] || printf '%q ' "${COLLECT[@]}" --dependency=afterany:'<array job id>' slurm/collect.sbatch; echo
  exit 0
fi
mkdir -p slurm/logs "$OUT"
JID=$("${ARRAY[@]}")
if [ "$JOBMODE" = inject ]; then echo "array job $JID (no collect job); logs in slurm/logs/; results: $OUT/$KIND/"; exit 0; fi
CID=$("${COLLECT[@]}" --dependency=afterany:"$JID" slurm/collect.sbatch)
echo "array job $JID, collect job $CID; logs in slurm/logs/; report: $OUT/collect_report.txt"
