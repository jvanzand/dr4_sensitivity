# validation: tests of the search and real-DR4 runs

Checks that the blind search behaves as intended, and runs it on real DR4 data. The synthetic
benchmarks are in [../synthetic/](../synthetic/README.md).

## Reliability tests

```bash
python -I validation/reliability_tests.py     # 12 checks, about 8 minutes
```

Noise alone exceeds the threshold at the stated rate; injected planets are found as
expected; the real Gaia-4 planet is found and nothing more.

| file | contents |
|---|---|
| `common.py` | helpers shared by every search run (search settings, found orbits, code version) |
| `run_reference_fits.py` | runs and saves the reference RV fits (`fits_rv/reference_fit.py`) |
| `reliability_tests.py` | the reliability tests |
| `fit_flags.py` | failure-mode log of the reference RV fits (jitter or e near a bound, P or K off from the literature, residual periodogram peak, ...) |
| `dr4_search.py` | Day-1 run: blind search of the real DR4 epochs of the fit-set systems, scored against the published orbits (Slurm array ready) |
| `recovery_plot.py` | recovery of the known companions vs period and median forecast SNR, with a binned completeness panel |
