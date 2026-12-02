# slurm: blind-search runs on a Slurm cluster

1. Edit `env.sh` (account, partitions, conda path, data and results folders; values marked TODO).
2. From the repository root on the login node, test first, then run:

```bash
slurm/submit.sh synthetic --smoke     # 2 tasks, TOI-1736 (5 seeds), M = 10
slurm/submit.sh synthetic             # all benchmark datasets
slurm/submit.sh dr4 --smoke           # 2 tasks, Gaia-4 and HD 114762 pre-release epochs, M = 10
slurm/submit.sh dr4                   # all fit-set systems with an epoch file in $DR4_DIR
```

Each run is an array job (`search.sbatch`; each task searches its share of the systems or
datasets) followed by a collect job (`collect.sbatch` -> `collect.py`), which writes
`collect_report.txt`, `rerun.txt` and the recovery plot into the results folder. Logs go to
`slurm/logs/`. Submitting again with `--out <same folder>` skips everything already done.
`--dry-run` prints the `sbatch` commands without submitting.

Synthetic runs need, besides the repository: the gaiamock scanning law (`gaiamock-download`),
the reference RV fits (`validation/results/reference_fits/*_fit.pkl`) and
`synthetic/data/gaia_dr3_astrometry.csv`; missing benchmark datasets are then made in the job.

`local_test.sh` checks all of this on a laptop without Slurm (`test/sbatch` stands in for
`sbatch`); it cannot check the cluster's own settings.
