# slurm: blind-search runs on a Slurm cluster

1. `env.sh` holds the Sirius settings (filled in 2026-12-02: account `bowler`, partition `main`,
   Miniforge, results in `/nodes/siriusb/work/bowler/judahvz/dr4_results`).
2. From the repository root on the login node, test first, then run:

```bash
slurm/submit.sh synthetic --smoke     # 2 tasks, TOI-1736 (5 seeds), M = 10
slurm/submit.sh synthetic             # all benchmark datasets
slurm/submit.sh census --smoke        # 2 tasks, HD 17155 (5 seeds), M = 10
slurm/submit.sh census --systems GJ876,HD17155   # a test subset at full settings
slurm/submit.sh census                # the census set: 185 recoverable hosts x 5 seeds (925 datasets)
slurm/submit.sh dr4 --smoke           # 2 tasks, Gaia-4 and HD 114762 pre-release epochs, M = 10
slurm/submit.sh dr4                   # all fit-set systems with an epoch file in $DR4_DIR
```

The census set (`synthetic/census_synthetic.py`, `benchmark.py --set census`) has one synthetic
dataset per seed for every census host with a recoverable companion, truths from the census
orbits. Its datasets are made once on the login node (or in the job, if missing):
`python -I synthetic/census_synthetic.py --prefetch` (host astrometry; logged in with
GAIA_USER/GAIA_PASSWORD), then `python -I synthetic/benchmark.py --set census generate`.
Timing (2026-12-02 subset test): about 20 s per dataset on 16 CPUs.

Each run is an array job (`search.sbatch`; each task searches its share of the systems or
datasets) followed by a collect job (`collect.sbatch` -> `collect.py`), which writes
`collect_report.txt`, `rerun.txt` and the recovery plot into the results folder. Logs go to
`slurm/logs/`. Submitting again with `--out <same folder>` skips everything already done.
`--dry-run` prints the `sbatch` commands without submitting.

At most `MAXRUN` array tasks run at once (`env.sh`; default 8 x 16 CPUs = 128, half of Sirius),
since Sirius has no per-user limits and its fair-share priority only orders the queue.
`MAXRUN=0 slurm/submit.sh ...` lifts the cap for a short run on an idle cluster.

Synthetic runs need, besides the repository: the gaiamock scanning law (`gaiamock-download`),
the reference RV fits (`validation/results/reference_fits/*_fit.pkl`) and
`synthetic/data/gaia_dr3_astrometry.csv`; missing benchmark datasets are then made in the job.

`local_test.sh` checks all of this on a laptop without Slurm (`test/sbatch` stands in for
`sbatch`); it cannot check the cluster's own settings.
