# synthetic: synthetic Gaia DR4 data

Code needed only while real DR4 data are not available (Judah, 2026-12-01). Everything here
makes or runs synthetic DR4 datasets of known RV systems. The reference RV fit they start
from is in `fits_rv/reference_fit.py`; the search settings are in `configs/search.toml`.

## Benchmarks

Synthetic Gaia DR4 data of known RV systems, five random seeds each. The planets' RV orbits
(period, eccentricity, phase, semi-amplitude) are the best fit to the real RVs; a known planet
the RVs do not detect keeps its published (NEA) orbit. The inclination and node are drawn at
random. Where the RVs need a long-term trend or an extra long-period orbit, a distant companion
that reproduces it is drawn and its acceleration added: real DR4 data will carry such motion on
top of the planets. It is not a target of the search. Gaia's scanning law and error model
(`gaiamock`) give realistic epochs and noise. The datasets are frozen in `benchmarks/` (kept locally, not in git),
so every version of the search runs on identical data.

![How a benchmark dataset is made](benchmark_example.png)

Sizes below are the star's astrometric wobble (seed 1).

| system | what it tests |
|---|---|
| π Men | strong long-period planet (b, 2.6 mas); the two inner planets (≤ 1 µas) must not be claimed |
| HD 111232 | moderate planet (b, 0.8 mas) beside a wide known companion (c, 46 yr) |
| HD 168443 | strong outer planet (c, 1.3 mas); weak inner planet (b, 57 µas); an extra 27 yr orbit from the RVs |
| HD 89707 | very high eccentricity (b, e = 0.95) |
| TOI-1736 | weak planet (c, 0.14 mas); linear RV trend |
| TOI-1694 | planets far below Gaia's reach (≤ 10 µas): nothing should be found |
| HD 147513 | weak planet (b, 0.14 mas); quadratic RV trend |
| μ Ara (HD 160691) | four planets: b (0.21 mas), c (1.3 mas), e (27 µas), d |
| HD 191939 | six planets; only f (0.37 mas) is within reach |
| HD 94340 | strong planet (b, 2.8 mas) with a 6.8 d companion (0.11 mas) |
| 70 Vir | one planet (b, 0.20 mas, 117 d) |
| HD 10180 | six low-mass planets (≤ 23 µas) and a linear RV trend |
| HD 43691 | one small signal (b, 24 µas, 37 d) |

The list is in `benchmarks.toml`; the search settings are in `../configs/search.toml`.

```bash
python -I synthetic/benchmark.py generate    # make datasets listed but missing (never overwrites)
python -I synthetic/benchmark.py run         # search them; products in synthetic/results/ (not in git)
python -I synthetic/benchmark.py redraw      # redraw every figure from saved products, no search
python -I synthetic/benchmark.py compare     # table against the stored reference results
```

## Census set

Every census host with a plausibly recoverable companion (185 hosts, 5 seeds each; 2026-12-02),
for the full-sample sensitivity runs. Most of these hosts have no RV tables, so the truth is
built from the census orbits (`sample/census_table.csv`: P, K, e, omega, Tp; unreported values
filled and recorded in the truth file) rather than a reference RV fit, with every census
companion of the host as a target and companions cut from the census as context. Epochs and
noise are those of the benchmarks. No RV-trend companions. Datasets in `benchmarks/census/`
(gitignored).

```bash
python -I synthetic/census_synthetic.py --prefetch          # host DR3 astrometry, once
python -I synthetic/benchmark.py --set census generate      # all 925 datasets (~2 s each)
python -I synthetic/benchmark.py --set census run --system GJ876
slurm/submit.sh census                                      # the whole set on Sirius
```

## Fit-set set

The synthetic twin of the real DR4 run (2026-12-02): every fit-set system with a real DR4
epoch file in `$DR4_DIR` (357 from jxuan's FlatHUB download), 5 seeds, truths from the census
orbits as in the census set. A host in both sets has the same datasets (same name and seed),
kept once in `benchmarks/census/`. Real and synthetic recovery of the same systems then
separate the search's own limits from effects of the real data.

```bash
python -I synthetic/census_synthetic.py --set fitset --prefetch   # host DR3 astrometry, once
slurm/submit.sh fitset --no-figures                               # on Sirius; DR4_DIR from slurm/env.sh
```

| file | contents |
|---|---|
| `census_synthetic.py` | makes a census-set dataset (truth from the census orbits) |
| `synthetic_dr4.py` | makes a benchmark dataset and its figure |
| `benchmark.py`, `benchmarks.toml` | runs, redraws and compares the benchmarks |
| `benchmarks/` | the frozen datasets (local only); `reference.json` (reference results) is in git |
