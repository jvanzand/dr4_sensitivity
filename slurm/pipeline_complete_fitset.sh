#!/bin/bash
# Complete the fit-set analysis once jxuan's FlatHUB Golden-sample download has finished
# (Judah, 2026-12-03). Runs unattended on the login node (internet for the Gaia archive;
# Slurm submissions); start it with
#   setsid nohup bash slurm/pipeline_complete_fitset.sh > LOG 2>&1 < /dev/null &
# Stages (each logged with a time stamp; a failed stage is logged and the next one runs):
#   1. wait for the last FlatHUB batch (golden_..._008 SUCCEEDED), re-running
#      flathub_complete_fitset.py every 15 min (it converts every newly complete fit-set
#      system from MD5-verified files, read-only on jxuan's data) until the whole manifest is
#      verified or the deadline (DEADLINE_UTC) passes
#   2. DataLink, one source per request, 3 at a time, for systems still missing
#      (datalink_fitset.py; GAIA_USER / GAIA_PASSWORD read from ~/.bashrc, never printed)
#   3. wait for the injection jobs already queued (16003 real, 16036 gaiamock remainder)
#   4. real-data blind search of every fit-set system with a file (resumes the 2026-12-02 run),
#      (recovery figure: step 8)
#   5. real-data injections for the new systems (resumes inject-real_20261202_2349)
#   6. DR3 host astrometry for the new systems (login node), then the synthetic twin of the
#      known companions on gaiamock data (resumes fitset_20261202_1926; also generates the
#      gaiamock no-companion files)
#   7. gaiamock injections for the new systems (resumes inject-gaiamock_20261202_2349; 30 min tasks)
#   8. the completeness maps (validation/accel_check.py, then validation/completeness_maps.py
#      --real and --inject, written to validation/figures/) and REPORT.txt
set -uo pipefail
cd "$(dirname "$0")/.."
source slurm/env.sh
export DR4_DIR RESULTS_ROOT
R="$RESULTS_ROOT"
ROOT=/nodes/siriusb/work/bowler/judahvz/dr4_epoch_astrometry
REPO="$PWD"
PY="$HOME/miniforge3/envs/$CONDA_ENV/bin/python"
JPY=/work/bowler/jxuan/gaiadr4/.venv/bin/python
STATUS=/work/bowler/jxuan/gaiadr4/projects/flathub_bulk_acquisition/validation/golden_worker_status.json
DEADLINE_UTC="${DEADLINE_UTC:-2026-12-03T12:00:00}"
SB=/nodes/siriusb/work/bowler/judahvz/dr4_results     # gaiamock runs, left on siriusb (2026-12-04)
DR4_RUN="$R/dr4_20261202_1912"
INJ_REAL="$R/inject-real_20261202_2349"
INJ_MOCK="$SB/inject-gaiamock_20261202_2349"
TWIN="$SB/fitset_20261202_1926"
OUT="${PIPE_OUT:-$R/pipeline_20261203}"
mkdir -p "$OUT" slurm/logs
log() { echo "[$(date -u '+%F %T') UTC] $*"; }
wait_jobs() { [ -z "$*" ] && return; local ids; ids=$(echo "$*" | tr ' ' ','); log "waiting for jobs $ids"
  while squeue -h -j "$ids" 2>/dev/null | grep -q .; do sleep 120; done; log "jobs $ids done"
  sacct -j "$ids" -X -n --format=State 2>/dev/null | sort | uniq -c | sed 's/^/    /'; }
submit() { local o; o=$("$@" 2>&1); echo "$o" | sed 's/^/    /' >&2
  echo "$o" | grep -oE '(array|collect) job [0-9]+' | grep -oE '[0-9]+' | tr '\n' ' '; }
coverage() { "$JPY" -I "$REPO/data_conversion/dr4_download/flathub_complete_fitset.py" "$REPO" "$ROOT" 2>&1 | grep -v '^  read' | sed 's/^/    /'; }
finished() { "$JPY" -I -c "import json; print(json.load(open('$ROOT/targets/fitset_coverage.json'))['download_finished'])" 2>/dev/null; }

log "pipeline start; output $OUT"

## 1. FlatHUB
while :; do
  log "FlatHUB worker: $("$JPY" -I -c "import json; s=json.load(open('$STATUS')); print(s['batch'], s['status'])" 2>&1)"
  coverage
  [ "$(finished)" = True ] && { log "manifest fully verified"; break; }
  [ "$(date -u +%s)" -ge "$(date -u -d "$DEADLINE_UTC" +%s)" ] && { log "deadline $DEADLINE_UTC passed; going on with what is verified"; break; }
  sleep 900
done

## 2. DataLink for what is still missing
eval "$(grep -E '^export GAIA_(USER|PASSWORD)=' ~/.bashrc)"
log "DataLink: $(wc -l < "$ROOT/targets/datalink_todo.txt") systems to try"
"$PY" -I "$REPO/data_conversion/dr4_download/datalink_fitset.py" "$ROOT" "$REPO" --workers 3 2>&1 | sed 's/^/    /'
log "derived files: $(ls "$DR4_DIR" | wc -l) of 686 fit-set systems (6 have no DR3 source_id)"

## 3. injection jobs already queued
wait_jobs 16003 16036

## 4. real-data blind searches
J=$(submit slurm/submit.sh dr4 --out "$DR4_RUN"); wait_jobs $J

## 5. real-data injections
J=$(submit slurm/submit.sh inject-real --out "$INJ_REAL"); wait_jobs $J

## 6. synthetic twin of the known companions (generates the gaiamock files)
"$PY" -I synthetic/census_synthetic.py --set fitset --prefetch 2>&1 | sed 's/^/    /'
J=$(submit slurm/submit.sh fitset --no-figures --out "$TWIN"); wait_jobs $J

## 7. gaiamock injections
export TIME=00:30:00; J=$(submit slurm/submit.sh inject-gaiamock --out "$INJ_MOCK"); wait_jobs $J

## 8. completeness maps and report (2026-12-05: one four-panel figure each)
"$PY" -I validation/accel_check.py "$DR4_RUN" 2>&1 | sed 's/^/    /'
"$PY" -I validation/accel_check.py --inject "$INJ_REAL" 2>&1 | sed 's/^/    /'
"$PY" -I validation/completeness_maps.py --real "$DR4_RUN" 2>&1 | sed 's/^/    /'
"$PY" -I validation/completeness_maps.py --inject "$INJ_REAL" 2>&1 | sed 's/^/    /'
{
  echo "Fit-set completion pipeline, finished $(date -u '+%F %T') UTC"
  echo "coverage: $(cat "$ROOT/targets/fitset_coverage.json" | tr -d '\n' | sed 's/  */ /g')"
  echo "DataLink: $(cat "$ROOT/raw/datalink_fitset/SUMMARY.json" 2>/dev/null | tr -d '\n' | sed 's/  */ /g')"
  echo "derived epoch files: $(ls "$DR4_DIR" | wc -l) of 686"
  for d in "$DR4_RUN" "$TWIN"; do echo "$d: $(ls -d "$d"/*/summary.json 2>/dev/null | wc -l) searched"; done
  for k in real gaiamock; do d=$([ $k = real ] && echo "$INJ_REAL" || echo "$INJ_MOCK")
    echo "$k injections: $(ls "$d/$k"/*/inj*.json 2>/dev/null | wc -l) in $(ls -d "$d/$k"/*/ 2>/dev/null | wc -l) stars"; done
  echo "figures (repository): validation/figures/recovery_dr4_snr.png, recovery_projected_snr.png, recovery_fraction_snr.png,"
  echo "         real_vs_synthetic.png, completeness_map_dr4.png, completeness_map_dr4_sma_mass.png"
  echo; cat validation/figures/completeness_map_dr4_summary.txt 2>/dev/null
} > "$OUT/REPORT.txt"
log "pipeline done; report $OUT/REPORT.txt"
