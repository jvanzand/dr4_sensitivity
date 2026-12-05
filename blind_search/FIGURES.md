# Figures

Only figures that belong to core usage are kept in git. Testing and comparison figures
are written to the gitignored `results/` folders and can be redrawn from saved files.

## Figure code

| Code | What it draws | Output |
|---|---|---|
| `plots.plot_step_sim`, called by `search.run_search(out_dir=..., label=...)` | one search step: the real ΔBIC periodogram with example noise-sampled periodograms and the simulated threshold; the histogram of the noise-sampled datasets' highest peaks with the Gumbel fit; the residuals before and after adding the detected companion | `<out_dir>/<label>_step<k>.png` |
| `plots.plot_orbits`, called by `search.run_search(out_dir=..., label=...)` after the last step (added 2026-12-03) | summary of a finished search: each detected companion's fitted orbit on the sky (east left), every DR4 transit drawn as a $\pm1\sigma$ segment along its scan direction at model position + along-scan residual, coloured by epoch; below, the along-scan signal against time with the model at each transit | `<out_dir>/<label>_orbits.png` |
| `plots.redraw_orbits` (`python -I blind_search/plots.py --orbits SUMMARY.json [OUT]`) | the same figure from a saved `validation/dr4_search.py` summary.json (no search) | `<summary dir>/<system>_orbits.png` |
| `plots.redraw_step` | the same figure, redrawn from a step saved by `search.run_search(save_dir=...)` (no search) | any path |
| `figtools.legend_clear`, `figtools.check_legends` | legends placed where they cover no data, and the check run before every save | (helpers) |
| `injection/injection_map.py plot` (`plot_map`) | the injection/recovery map: every injection with smoothed completeness contours | `injection/figures/<results-file-stem>.png` |
| `synthetic/synthetic_dr4.py` (`process_figure`) | how a benchmark dataset is made: RVs and reference fit, ground truth, zero-planet model, injected data | `synthetic/results/figures/synthetic_<system>_seed<k>.png` |
| `synthetic/benchmark.py run` / `redraw` | the step figures of every benchmark dataset | `synthetic/results/<system>_seed<k>/` |
| `docs/make_pipeline_cartoon.py` | cartoon of the whole pipeline, DR4 download to assessment, 7 steps (needs TeX) | `docs/pipeline_cartoon.png` |
| `docs/make_flowchart_simple.py` | the simple algorithm flowchart (output not in git since 2026-12-01) | `docs/search_flowchart.png` |
| `docs/make_flowchart.py` | the detailed developer flowchart with the mathematics (needs TeX) | `docs/search_flowchart_detailed.png` |
| `docs/make_census_flowchart.py` | cartoon of the sample cuts: NEA and literature catalogs -> census (2667) -> stage 1 (1989 systems) -> fit set (686 systems), the sample of both the real DR4 search and the synthetic run, with a side column for the S/N and period cuts that define "plausibly recoverable" (189 -> 181 companions); checks its counts against `sample/census_table.csv` and `sample/stage1_catalog.csv` | `docs/census_flowchart.png` |

## Figure files in git

- `docs/pipeline_cartoon.png` (cartoon, whole pipeline), `docs/search_flowchart_detailed.png` (developer),
  `docs/census_flowchart.png` (cartoon, sample cuts; added 2026-12-02).
- Removed 2026-12-01 (Judah): `docs/gaia4_real_step1.png`, `gaia4_real_step2.png` (step figures on the real
  Gaia-4 data) and `docs/search_flowchart.png` (simple flowchart); regenerate them with the code above.
- `../injection/figures/injection_map_M50.png`, `injection_map_M100.png`,
  `injection_map_efap.png`: the 2000-injection maps (simulated threshold with 50 and 100
  noise-sampled datasets; eFAP threshold, same injections).

## Removed figure code (can be restored)

**Presentation figure of one benchmark dataset** (`<stem>_presentation.png`, e.g. `TOI1736_seed1_presentation.png`;
made 2026-11-16 for slides, written to `tmp_figures/`, deleted 2026-12-01). Code: `validation/presentation.py`
(function `presentation_figure(stem, out_dir)`), removed 2026-12-01; restore it with
`git show df11c4c~1:validation/presentation.py > synthetic/presentation.py` and change its imports (`benchmark`,
`synthetic_dr4` are now in `synthetic/`, `rv_model` in `fits_rv/`). It reads saved products only (no fitting
or searching): the benchmark dataset and truth (`synthetic/benchmarks/`), the saved reference RV fit, and the run's
saved steps and `summary.json` (`synthetic/benchmark.py run`). One tall page (26 x 38 in, 200 dpi):
- (a) the RVs and the reference RV fit that sets the injected planets;
- (b) the blind search step by step: each step's Delta-BIC periodogram, the simulated threshold, the decision;
- (c) each planet's orbit on the sky, injected vs recovered;
- (d) the star's total motion over DR4 from all companions, injected vs the search's final model;
- (e) known vs recovered: star's astrometric semi-major axis vs period;
- (f) table of injected vs recovered elements;
- (g, h) the along-scan data the search fits, its final model and the residuals.
The detailed diagnostic figures (`synthetic_dr4.process_figure`, `benchmark.summary_figure`, the step figures)
carry the same information in more detail.

Removed code and figures are kept in the backup archives next to the repository
(`gaia_dr4_sensitivity_blind_search_backup_2026-11-13.tar.gz`,
`gaia_dr4_sensitivity_backup_2026-11-16.tar.gz`,
`gaia_dr4_rv_sensitivity_backup_2026-12-01_before_rv_strip.tar.gz`).
