# Settings for the Slurm jobs. The only file to edit for Sirius. Read by slurm/submit.sh,
# slurm/search.sbatch and slurm/collect.sbatch. Any variable can also be set in the
# environment before submitting (it then wins over the default here).
# Values marked TODO are not known yet (Judah to fill in for Sirius).

# Repository on the cluster: jobs run from here (submit from the repository root).
export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

# Python environment (environment.yml): conda's activation script and the environment name.
export CONDA_SH="${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}"     # TODO: Sirius path
export CONDA_ENV="${CONDA_ENV:-gaia_dr4_sensitivity}"

# Slurm account and partitions (empty = cluster default).
export SLURM_ACCT="${SLURM_ACCT:-}"                  # TODO
export PARTITION="${PARTITION:-}"                    # TODO: partition of the full runs
export PARTITION_SMOKE="${PARTITION_SMOKE:-$PARTITION}"   # TODO: a short/debug partition, if any

# Resources of one array task (one task runs its share of the systems/datasets in turn,
# with CPUS worker processes for the noise-sampled datasets).
export CPUS="${CPUS:-16}"
export MEM="${MEM:-8G}"
export TIME="${TIME:-02:00:00}"
export TIME_SMOKE="${TIME_SMOKE:-00:20:00}"
export NTASKS_DR4="${NTASKS_DR4:-50}"                # 686 fit-set systems -> about 14 per task
export NTASKS_SYNTHETIC="${NTASKS_SYNTHETIC:-20}"    # 100 benchmark datasets -> 5 per task

# Data and results (large; keep them outside the repository, e.g. on scratch).
export DR4_DIR="${DR4_DIR:-$PROJECT_DIR/../dr4_epochs}"         # TODO: <source_id>.csv per system
export RESULTS_ROOT="${RESULTS_ROOT:-$PROJECT_DIR/../dr4_results}"   # TODO

# One thread per process: the parallelism is the process pool.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg

activate_env() {
    # shellcheck disable=SC1090
    source "$CONDA_SH" && conda activate "$CONDA_ENV"
}
