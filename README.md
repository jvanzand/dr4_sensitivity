# Gaia DR4 sensitivity from known RV giant planets

Gaia's fourth data release (DR4, due 2 December 2026) will publish the measured
position of every star at each Gaia transit (its epoch astrometry). A giant planet
pulls its star around a small orbit, so these positions can reveal it. This
repository measures how reliably DR4 alone recovers giant planets that radial-velocity
(RV) surveys already know, and turns the result into an empirical map of which planets
DR4 can detect. Its main tool, [`blind_search/`](blind_search/README.md), finds
companions in Gaia epoch astrometry without any prior knowledge of the planets.

## What is in the repository

| folder | contents |
|---|---|
| `blind_search/` | the blind companion search (quick start below) |
| `injection/` | injection/recovery: what the search can find |
| `validation/` | reliability tests of the search; runs on real DR4 data |
| `synthetic/` | synthetic DR4 data of known RV systems (benchmarks); needed only until real DR4 data exist |
| `sample/` | catalog of known giant planets and brown dwarfs found by RV surveys |
| `rv_data/` | the RV measurements of those systems, from public archives |
| `fits_rv/`, `configs/` | fits of the RV measurements |
| `data_conversion/` | Gaia DR4 pre-release epoch astrometry for 12 stars |
| `tests/` | tests |
| `slurm/` | scripts to run the searches on a Slurm cluster |

## Quick start: the blind companion search

**1. Install** (conda; Python 3.14), from the repository root:

```bash
conda env create -f environment.yml
conda activate gaia_dr4_sensitivity
python -I tests/test_blind_search.py --quick      # about 1.5 minutes, ends with "all passed"
```

**2. Run a search.** Save this as `my_search.py` in the repository root. The example
data are the Gaia-4 pre-release epoch astrometry (any Gaia epoch-astrometry CSV in the
archive layout works).

```python
import sys
sys.path.insert(0, 'blind_search')
import data, model, search


def main():
    channel = data.load_gaia_dr4('data_conversion/GaiaDR4_data_Gaia4.csv')
    result = search.run_search(model.Stack([channel]),
                               fap=1e-3,            # false-alarm probability per decision
                               out_dir='my_results', label='gaia4')
    for k, (P, e, M0) in enumerate(result['known'], start=1):
        print(f'companion {k}: P = {P:.1f} d, e = {e:.2f}')


if __name__ == '__main__':      # required: the search uses worker processes
    main()
```

```bash
python -I my_search.py          # about 10 s per step on a 12-core machine
```

It prints one line per step and stops at the first step with no detection:

```
  step 1: highest peak 181.3 at 562.3 d vs threshold 24.6 -> DETECTED  [9 s]
  step 2: highest peak -13.6 at 191.5 d vs threshold 11.4 -> not detected  [11 s]
companion 1: P = 577.4 d, e = 0.40
```

Gaia-4 b is found at step 1; nothing more is found at step 2. Each step also writes a
figure to `my_results/`: the real periodogram against example noise-sampled
periodograms and the detection threshold, how the threshold is built, and the residuals
before and after adding the companion.

**3. Ask what the search can find** (injection/recovery map; about 95 minutes for 2000
injections, resumable):

```bash
python -I injection/injection_map.py run --n 2000 --out injection/results/my_map.jsonl
python -I injection/injection_map.py plot --out injection/results/my_map.jsonl
```

![Injection/recovery map on the Gaia-4 epochs](injection/figures/injection_map_M50.png)

*Each dot is an injected planet (blue: recovered, orange: not). Contours show the
fraction recovered.*

**4. Rerun the benchmarks** (synthetic DR4 data of known RV systems, frozen in
`synthetic/benchmarks/`) and compare with the stored reference:

```bash
python -I synthetic/benchmark.py run
python -I synthetic/benchmark.py compare
```

More in [blind_search/README.md](blind_search/README.md),
[injection/README.md](injection/README.md), [validation/README.md](validation/README.md) and
[synthetic/README.md](synthetic/README.md).
