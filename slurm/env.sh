# Settings for the Slurm jobs. The only file to edit for Sirius. Read by slurm/submit.sh,
# slurm/search.sbatch and slurm/collect.sbatch. Any variable can also be set in the
# environment before submitting (it then wins over the default here).
# Sirius values filled in 2026-12-02: partition main (siriusa + siriusb, 128 CPUs each,
# 3-day limit), account bowler; both nodes see $HOME and /nodes/siriusb/work.

# Repository on the cluster: jobs run from here (submit from the repository root).
export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

# Python environment (environment.yml): conda's activation script and the environment name.
export CONDA_SH="${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}"
export CONDA_ENV="${CONDA_ENV:-gaia_dr4_sensitivity}"

# Slurm account and partitions (empty = cluster default).
export SLURM_ACCT="${SLURM_ACCT:-bowler}"
export PARTITION="${PARTITION:-main}"
export PARTITION_SMOKE="${PARTITION_SMOKE:-$PARTITION}"   # Sirius has no separate debug partition

# Resources of one array task (one task runs its share of the systems/datasets in turn,
# with CPUS worker processes for the noise-sampled datasets).
export CPUS="${CPUS:-16}"
export MEM="${MEM:-8G}"
export TIME="${TIME:-auto}"                   # auto: submit.sh scales it with the datasets per task; or HH:MM:SS
export TIME_SMOKE="${TIME_SMOKE:-00:20:00}"
export NTASKS_DR4="${NTASKS_DR4:-50}"                # 686 fit-set systems -> about 14 per task
export NTASKS_SYNTHETIC="${NTASKS_SYNTHETIC:-20}"    # 100 benchmark datasets -> 5 per task
export NTASKS_CENSUS="${NTASKS_CENSUS:-20}"          # 925 census datasets (185 hosts x 5 seeds) -> about 46 per task
export NTASKS_FITSET="${NTASKS_FITSET:-40}"          # fitset: 5 x the systems with a DR4 file (357 -> 1785 datasets, ~45 per task)
export NTASKS_INJECT="${NTASKS_INJECT:-40}"          # injections: 9 per star (357 real -> 3213, ~80 per task)
# At most MAXRUN array tasks run at once (sbatch --array=...%MAXRUN), so a long run leaves room
# for others: Sirius has no per-user limits (2026-12-02). Default 8 x 16 CPUs = 128, half of the
# cluster (2 nodes x 128). MAXRUN=0 removes the cap (e.g. a short burst on an idle cluster).
export MAXRUN="${MAXRUN:-8}"

# Data and results (large; keep them outside the repository, on siriusb's /work).
export DR4_DIR="${DR4_DIR:-/nodes/siriusb/work/bowler/judahvz/dr4_epoch_astrometry/derived}"   # <source_id>.csv per system
## Results in the repo (gitignored validation/results/; Judah, 2026-12-04). Large runs (step figures,
## GB scale) go to siriusb instead: RESULTS_ROOT=/nodes/siriusb/work/bowler/judahvz/dr4_results
export RESULTS_ROOT="${RESULTS_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/validation/results}"

# One thread per process: the parallelism is the process pool.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg

activate_env() {
    # shellcheck disable=SC1090
    source "$CONDA_SH" && conda activate "$CONDA_ENV"
}
