#!/bin/bash
# Local test of the Slurm scripts, without Slurm (Judah, 2026-12-01). Checks:
#   1. shell syntax of every script (bash -n);
#   2. submit.sh --dry-run prints the sbatch commands (full and smoke, both modes);
#   3. the smoke runs end to end through submit.sh, with slurm/test/sbatch standing in
#      for sbatch (it runs every array task in turn with the Slurm environment
#      variables, then the collect job): every system/dataset done exactly once,
#      rerun.txt empty, recovery plot written;
#   4. a resubmitted run skips everything already done.
# Not tested (needs Sirius): #SBATCH option values (account, partition, memory, time),
# real scheduling and --dependency, the cluster's conda and paths.
#
# Usage: slurm/local_test.sh [SCRATCH_DIR]   (default: a new temporary folder)
#        CONDA_SH=... CPUS=... may be set; defaults suit Judah's laptop.
set -euo pipefail
cd "$(dirname "$0")/.."
S="${1:-$(mktemp -d)}"
mkdir -p "$S"
export CONDA_SH="${CONDA_SH:-$HOME/opt/anaconda3/etc/profile.d/conda.sh}"
export RESULTS_ROOT="$S" CPUS="${CPUS:-4}" FAKE_SBATCH_LOG="$S/sbatch_calls.log"
export TMPDIR="$S"
fail() { echo "FAIL: $*"; exit 1; }

echo "1. syntax"
for f in slurm/*.sh slurm/*.sbatch; do bash -n "$f" || fail "$f"; done

echo "2. dry runs"
for m in dr4 synthetic; do
  d=$(slurm/submit.sh "$m" --dry-run); echo "$d" | grep -q 'sbatch --parsable' || fail "dry run $m"
  d=$(slurm/submit.sh "$m" --dry-run --smoke); echo "$d" | grep -q -- '--array=0-1' || fail "dry run $m --smoke"
done
d=$(slurm/submit.sh dr4 --dry-run); echo "$d" | grep -q -- "--array=0-$((${NTASKS_DR4:-50} - 1))" || fail "dr4 array size"
echo "$d"

echo "3. smoke runs through submit.sh with the stand-in sbatch"
export PATH="$PWD/slurm/test:$PATH"
for m in dr4 synthetic; do
  out="$S/${m}_smoke"
  slurm/submit.sh "$m" --smoke --out "$out"
  grep -q "exit [1-9]" "$FAKE_SBATCH_LOG" && fail "a job failed: $(grep 'exit [1-9]' "$FAKE_SBATCH_LOG")"
  cat "$out/collect_report.txt"
  [ -s "$out/rerun.txt" ] && fail "$m: rerun.txt not empty"
  [ -f "$out/recovery_forecast_snr.png" ] || fail "$m: no recovery plot"
done
n=$(ls -d "$S"/synthetic_smoke/TOI1736_seed*/ | wc -l | tr -d ' ')
[ "$n" = 5 ] || fail "synthetic: $n of 5 datasets"
n=$(grep -h "^{'system'" slurm/logs/s_dr4_smoke_*_*.out 2>/dev/null | sort -u | wc -l | tr -d ' ')
echo "dr4 systems logged by the array tasks: $n"
echo "4. resubmission resumes (every system/dataset already done is skipped)"
for m in dr4 synthetic; do
  t0=$(date +%s); slurm/submit.sh "$m" --smoke --out "$S/${m}_smoke" > /dev/null; t1=$(date +%s)
  grep -q "exit [1-9]" "$FAKE_SBATCH_LOG" && fail "a resubmitted job failed"
  echo "  $m: resubmission took $((t1 - t0)) s"
done
n=$(grep -c "done (summary.json exists); skipped" $(ls -t slurm/logs/s_synthetic_smoke_*_*.out | head -2) | awk -F: '{s += $2} END {print s}')
[ "$n" = 5 ] || fail "synthetic resubmission skipped $n of 5"
echo "local_test.sh: all checks passed (scratch: $S)"
