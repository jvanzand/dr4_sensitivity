"""Benchmark runner for the blind astrometric search.

The benchmark set (synthetic/benchmarks.toml) is a list of known RV systems,
each with one or more frozen synthetic DR4 datasets (synthetic/benchmarks/,
made by synthetic_dr4.py). Every version of the search runs on the same data,
so results can be compared over time.

Modes:
  generate   make the listed datasets that do not exist yet (never overwrites);
             `--system NAME --seed K` makes one (then add K to the toml)
  run        search every dataset (or `--system NAME`) with the toml settings;
             saves every step's products, step figures, a summary.json and the
             known-vs-recovered summary figure in synthetic/results/<NAME>_seed<K>/
             (not in git)
  redraw     redraw every figure from the saved products (no search): step
             figures, the known-vs-recovered summary figure and the
             synthetic-data process figure
  compare    table of the current results against the stored reference
             (synthetic/benchmarks/reference.json, in git; the datasets are local only since 2026-12-01);
             `--update-reference` replaces the reference with the current
             results

Matching: an injected companion is recovered if a detection's period is within
`match_tol` of its period (nearest first, one detection per companion); a
detection matching no injected companion is spurious.

Usage:  python -I synthetic/benchmark.py run [--system HD39091]
        Cluster options (run, generate): --task I --ntasks N (this task's share of the
        datasets: I, I+N, ...; I defaults to SLURM_ARRAY_TASK_ID); run only: --resume
        (skip datasets with a summary.json), --cpus C (worker processes; default
        SLURM_CPUS_PER_TASK), --out DIR (results folder), --M, --max-companions
        (override the search settings, for smoke tests), --no-figures (no step or summary
        figures, about half the time per dataset; draw them later with redraw).
        Dataset set (every mode): --set benchmarks (default; benchmarks.toml) or
        --set census (every census host with a recoverable companion, truths from the
        census orbits: census_synthetic.py; datasets in synthetic/benchmarks/census/).
Test mode:  python -I synthetic/benchmark.py --test   (the toml parses, every
            listed dataset exists, a saved step reloads; no search)
"""

import datetime
import json
import os
import sys
import tomllib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for _d in ('blind_search', 'injection', 'fits_rv', 'validation'):
    sys.path.insert(0, os.path.join(ROOT, _d))
sys.path.insert(0, HERE)
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')

import data  # noqa: E402
import model  # noqa: E402
import orbit  # noqa: E402
from common import JITTER_PRIOR, code_version, found_orbits, search_config  # noqa: E402,F401  (shared with real-DR4 runs)

CONFIG = os.path.join(HERE, 'benchmarks.toml')
BENCH = os.path.join(HERE, 'benchmarks')
RESULTS = os.path.join(HERE, 'results')
REFERENCE = os.path.join(BENCH, 'reference.json')
SET = 'benchmarks'     # dataset set: 'benchmarks' (benchmarks.toml) or 'census' (census_synthetic.py)


def use_set(name):
    """Switch the dataset set (`--set`; Judah, 2026-12-02). 'census': every census
    host with a recoverable companion, truths from the census orbits, datasets in
    synthetic/benchmarks/census/ (gitignored), results by default in
    synthetic/results/census/. The search settings are the same for both sets."""
    global SET, BENCH, RESULTS, REFERENCE
    if name not in ('benchmarks', 'census', 'fitset'):
        raise ValueError(f'unknown set {name!r}')
    SET = name
    if name in ('census', 'fitset'):      # census-orbit datasets, one folder for both sets
        import census_synthetic
        BENCH = census_synthetic.OUT_DIR
        RESULTS = os.path.join(HERE, 'results', name)
        REFERENCE = os.path.join(BENCH, 'reference.json')


def config():
    """The systems of the current set (benchmarks.toml, or the census set) plus the
    [search] settings of configs/search.toml (moved there 2026-12-01)."""
    if SET in ('census', 'fitset'):
        import census_synthetic
        return dict(system=census_synthetic.systems(which=SET), search=search_config())
    return dict(tomllib.load(open(CONFIG, 'rb')), search=search_config())


def datasets(cfg, system=None):
    """(name, label, seed, stem) of every listed dataset (or of the systems named in
    `system`: one name, or several separated by commas)."""
    want = set(system.split(',')) if system else None
    out = []
    for s in cfg['system']:
        if want and s['name'] not in want:
            continue
        out += [(s['name'], s['label'], k, f"{s['name']}_seed{k}") for k in s['seeds']]
    return out


def load(stem):
    truth = json.load(open(os.path.join(BENCH, f'{stem}_truth.json')))
    stack = model.Stack([data.load_gaia_dr4(os.path.join(BENCH, f'{stem}.csv'))])
    return stack, truth




def match(found, truth, tol):
    """Pair injected companions with detections (nearest period first, within
    tol). The trend companion (role 'trend', which stands in for the RV
    trend) is not a target and is never matched: the search models such a
    signal with trend terms (acceleration, jerk), reported by
    `trend_summary`. A context companion (role 'context': known, but cut
    from the sample, e.g. SMA > 5 AU) is matched like a target, so finding it
    is not a spurious detection, but it is not counted as a target. Returns
    (rows per injected companion, unmatched detections)."""
    left = list(range(len(found)))
    rows = []
    for c in sorted(truth['companions'], key=lambda c: -c['derived']['a_star_mas']):
        P = c['rv_based']['P_d']
        cand = [] if c.get('role') == 'trend' else [i for i in left if abs(found[i]['P_d']/P - 1) < tol]
        i = min(cand, key=lambda i: abs(found[i]['P_d']/P - 1)) if cand else None
        if i is not None:
            left.remove(i)
        rows.append(dict(name=c['name'], role=c.get('role', 'target'), P_true=P, e_true=c['rv_based']['e'],
                         a_star_true_mas=c['derived']['a_star_mas'], inc_true_deg=c['random']['inc_deg'],
                         found=found[i] if i is not None else None))
    return rows, [found[i] for i in left]




def run_jitter_prior(stem):
    """The jitter prior a saved run used (its summary.json settings; None if
    absent: runs before 2026-11-30 had no pair term), so figures are redrawn
    with the same jitter fit."""
    p = os.path.join(RESULTS, stem, 'summary.json')
    s = json.load(open(p))['settings'] if os.path.exists(p) else {}
    return JITTER_PRIOR[s.get('jitter_prior', 'none')]


FIGURES = True     # False (run --no-figures): no step or summary figures; the saved products
                   # (step*.npz, summary.json) are kept, so redraw can draw them later


def pool(cpus=None):
    """Process pool for the noise-sampled datasets: `cpus` workers, else
    SLURM_CPUS_PER_TASK, else all CPUs but one (os.cpu_count() would
    oversubscribe a Slurm allocation)."""
    from concurrent.futures import ProcessPoolExecutor
    n = cpus or int(os.environ.get('SLURM_CPUS_PER_TASK', 0)) or max(1, (os.cpu_count() or 2) - 1)
    return ProcessPoolExecutor(n)


def run(system=None, task=0, ntasks=1, resume=False, cpus=None, overrides=None):
    """Search the listed datasets (or one system's). task/ntasks: this array
    task's share (datasets task, task + ntasks, ...); resume: skip datasets
    whose summary.json exists; overrides: search settings replaced (e.g. a
    smoke test's M)."""
    import search
    cfg = config()
    s = dict(cfg['search'], **(overrides or {}))
    with pool(cpus) as ex:
        for name, label, seed, stem in datasets(cfg, system)[task::ntasks]:
            if resume and os.path.exists(os.path.join(RESULTS, stem, 'summary.json')):
                print(f'{stem}: done (summary.json exists); skipped', flush=True)
                continue
            _run_one(search, s, name, label, seed, stem, ex)


def _run_one(search, s, name, label, seed, stem, ex):
    if not os.path.exists(os.path.join(BENCH, f'{stem}.csv')):
        print(f'{stem}: no dataset yet (run generate); skipped', flush=True)
        return
    stack, truth = load(stem)
    out = os.path.join(RESULTS, stem)
    if os.path.isdir(out):                 # a previous run's steps must not outlive it (redraw reads them all)
        import glob
        for f in glob.glob(os.path.join(out, 'step*.npz')) + glob.glob(os.path.join(out, f'{stem}_step*.png')):
            os.remove(f)
    periods = [c['rv_based']['P_d'] for c in truth['companions']]
    print(f'{stem} ({label}): {stack.n} transits over {stack.span:.0f} d; injected periods '
          f'{[round(p, 2) for p in periods]}', flush=True)
    res = search.run_search(stack, executor=ex, M=s['M'], fap=s['fap'], pmin=s['pmin_d'],
                            max_companions=s['max_companions'], truth=periods, tol=s['match_tol'],
                            label=stem, out_dir=out if FIGURES else None, save_dir=out,
                            truth_label='injected period',
                            e_max=s.get('e_max'), max_trend=s.get('max_trend', 0),
                            jitter_prior=JITTER_PRIOR[s.get('jitter_prior', 'pairs')])
    found = found_orbits(res['stack'], res['known'])
    rows, spurious = match(found, truth, s['match_tol'])
    steps = [{k: v for k, v in st.items() if k not in ('dbic', 'maxima', 'known_before', 'known_after')}
             for st in res['steps']]
    summary = dict(dataset=stem, system=name, label=label, seed=seed, settings=s, set=SET,
                   code_version=code_version(), date=datetime.date.today().isoformat(),
                   n_transits=int(stack.n), span_d=float(stack.span), steps=steps, found=found, companions=rows,
                   spurious=spurious, trend=res['trend'], trend_log=res['trend_log'])
    json.dump(summary, open(os.path.join(out, 'summary.json'), 'w'), indent=1, default=float)
    for r in rows:
        f = r['found']
        print(f"  {r['name']}: P = {r['P_true']:.2f} d, a_star = {r['a_star_true_mas']:.3g} mas -> "
              + (f"FOUND P = {f['P_d']:.2f} d, e = {f['e']:.3f}, a_star = {f['a_star_mas']:.3g} mas"
                 if f else 'not found'))
    for f in spurious:
        print(f"  SPURIOUS: P = {f['P_d']:.2f} d, a_star = {f['a_star_mas']:.3g} mas")
    if not FIGURES:                        # --no-figures: products only; draw later with redraw
        return
    try:                                   # a figure problem must not stop the searches
        print('wrote', summary_figure(stem))
    except Exception as e:
        print(f'  SUMMARY FIGURE FAILED for {stem}: {e!r} (search products are saved)', flush=True)


TERM = {1: 'acceleration', 2: 'jerk'}
FINAL = ('no trend terms', 'acceleration', 'acceleration + jerk')


def trend_summary(s):
    """How the search handled long-term motion, from a summary.json: every
    trend test (term, adopted or not, FAP) and move, and the final model."""
    out = []
    for x in s.get('trend_log', []):
        a = x['action']
        if 'adopted' in x:                                   # tests before the first companion
            k = int(a.rsplit('-> ', 1)[1])
            out.append(f"{TERM[k]} {'adopted' if x['adopted'] else 'not warranted'} (FAP {x['fap']:.1g})")
        elif a.startswith('companion replaces'):
            out.append(f"a new companion replaced trend terms ({a.split('(')[1].rstrip(')')})")
        elif x.get('dropped'):
            out.append(f"{TERM[int(a.split()[3])]} dropped once companions were in (FAP {x['fap']:.1g})")
    return '; '.join(out + [f"final model: {FINAL[s.get('trend', 0)]}"])


def trend_columns(st):
    """Indices of the astrometric trend columns (acceleration, jerk) in
    st.baseline_names."""
    return [i for i, n in enumerate(st.baseline_names) if n.split(':')[1].startswith(('acc_', 'jerk_'))]


def trend_values(st, coef):
    """The fitted trend terms as text. The model column is c dt^2 (dt in yr
    from the mean epoch), so the acceleration is 2c; the jerk column is c dt^3,
    so the jerk (rate of change of the acceleration) is 6c."""
    v = {st.baseline_names[i].split(':')[1]: coef[i] for i in trend_columns(st)}
    out = [f"acceleration (RA*, Dec) = ({2*v['acc_ra']:.3g}, {2*v['acc_dec']:.3g}) mas/yr$^2$"]
    if 'jerk_ra' in v:
        out.append(f"jerk = ({6*v['jerk_ra']:.3g}, {6*v['jerk_dec']:.3g}) mas/yr$^3$")
    return ',\n'.join(out)


def al_panels(fig, spec_l, spec_r, stack, s, legs):
    """Left: the along-scan positions (the data the search fits, one per
    transit) minus the fitted position, proper motion and parallax, with the
    rest of the search's final model (companions and any acceleration / jerk
    terms) at each transit. Right: residuals to the full model. Errors include
    the fitted jitter."""
    t_yr = lambda t: 2000 + (t - 51544.5)/365.25          # noqa: E731
    st = stack.with_trend(s.get('trend', 0))
    known = [(f['P_d'], f['e'], np.radians(f['M0_deg'])) for f in s['found']]
    X = st.design(known)
    coef, resid, _, s2 = st.fit_free_jitter(X)
    n5 = 5                                                   # ra0, dec0, pmra, pmdec, plx
    assert [n.split(':')[1] for n in st.baseline_names[:n5]] == ['ra0', 'dec0', 'pmra', 'pmdec', 'plx']
    rest = X[:, n5:]@coef[n5:]
    err = np.sqrt(st.err**2 + s2[st.chan])
    what = ' + '.join([f'{len(known)} companion(s)'] + (['acceleration'] if st.trend >= 1 else [])
                      + (['jerk'] if st.trend >= 2 else []))
    ax = fig.add_subplot(spec_l)
    ax.errorbar(t_yr(st.t), st.y - X[:, :n5]@coef[:n5], err, fmt='o', color='C1', ms=5, lw=1,
                label='along-scan data minus fitted position, proper motion, parallax')
    ax.plot(t_yr(st.t), rest, 'x', color='k', ms=8, mew=1.5,
            label=f'fitted model: {what}' + (';\n' + trend_values(st, coef) if st.trend else ' (no trend terms)'))
    ax.axhline(0, color='0.5', lw=1)
    ax.set_xlabel('year')
    ax.set_ylabel('along-scan offset (mas)')
    ax.set_title("The data the search fits (along scan, one point per transit) and its final model", fontsize=17)
    legs.append((ax, dict(fontsize=13)))
    ax = fig.add_subplot(spec_r)
    chi2 = float(np.sum((resid/err)**2))
    ax.errorbar(t_yr(st.t), resid*1e3, err*1e3, fmt='o', color='C0', ms=5, lw=1,
                label=f'data minus the full model ($\\chi^2$ = {chi2:.0f} for {st.n} transits; '
                      f'jitter {np.sqrt(s2[0])*1e3:.0f} $\\mu$as)')
    ax.axhline(0, color='0.5', lw=1)
    ax.set_xlabel('year')
    ax.set_ylabel(r'residual ($\mu$as)')
    ax.set_title('Residuals to the final model', fontsize=17)
    legs.append((ax, dict(fontsize=13)))


def real_truth(s):
    """Stand-in truth for a search of real DR4 data (summary.json with a
    'data' key, from the reference RV fit): rows in the format of `match`, and
    companions in the truth-file format with the RV-based P and e and the
    minimum star's a (sin i = 1, from K, P, e and the host mass); i, omega
    and Omega are not known (NaN). Host mass and parallax: the system's
    seed-1 benchmark truth file (`fixed`)."""
    import injection
    import synthetic_dr4 as sd
    fx = json.load(open(os.path.join(BENCH, f"{s['system']}_seed1_truth.json")))['fixed']
    rows, comps = [], []
    for r in s['companions']:
        msini = sd.true_mass_mj(r['P_ref'], r['e_ref'], r['K_ms'], np.pi/2, fx['mstar_msun'])
        m_sun = msini*injection.GM_JUP/injection.GM_SUN
        a_au = ((fx['mstar_msun'] + m_sun)*(r['P_ref']/365.25)**2)**(1/3)
        a_min = a_au*fx['parallax_mas']*m_sun/(fx['mstar_msun'] + m_sun)
        rows.append(dict(name=r['name'], role='target' if r['role'] == 'sample' else r['role'],
                         P_true=r['P_ref'], e_true=r['e_ref'], a_star_true_mas=a_min, found=r['found']))
        comps.append(dict(name=r['name'], rv_based=dict(P_d=r['P_ref'], e=r['e_ref'], omega_star_deg=np.nan),
                          derived=dict(a_star_mas=a_min), random=dict(inc_deg=np.nan, Omega_deg=np.nan)))
    return dict(rows=rows, companions=comps)


def _angle_diff(a, b):
    return (a - b + 180) % 360 - 180


def summary_figure(stem):
    """Known (injected, from the RV reference fit) versus blindly recovered
    companions of one benchmark dataset, from its saved summary.json (no
    search): (left) star's astrometric semi-major axis versus period, with
    the searched period range and the median per-transit error; (right) the
    star's sky orbit, injected versus recovered; (bottom) a table of the orbit
    elements. Written to synthetic/results/<stem>/<stem>_summary.png."""
    import matplotlib
    matplotlib.rc_file(os.path.join(ROOT, 'matplotlibrc'))
    import matplotlib.pyplot as plt
    import figtools
    import synthetic_dr4 as sd
    s = json.load(open(os.path.join(RESULTS, stem, 'summary.json')))
    real = 'data' in s                                   # a search of real DR4 data (no injected truth)
    if real:
        stack, truth = model.Stack([data.load_gaia_dr4(os.path.join(ROOT, s['data']))]), real_truth(s)
        s = dict(s, companions=truth['rows'], label=s.get('label', next((x['label'] for x in config()['system']
                                                          if x['name'] == s['system']), s['system'])))
    else:
        stack, truth = load(stem)
    stack = stack.with_jitter_prior(run_jitter_prior(stem))
    cfg = s['settings']
    pmin, pmax = cfg['pmin_d'], 2*stack.span
    sig = float(np.median(stack.err))
    comps = {c['name']: c for c in truth['companions']}
    rows = s['companions']
    targets = [r for r in rows if r.get('role', 'target') == 'target']
    n_found = sum(r['found'] is not None for r in targets)

    fig = plt.figure(figsize=(22, 24))
    gs = fig.add_gridspec(3, 2, width_ratios=[1.35, 1], height_ratios=[1, 0.7, 0.42], hspace=0.32, wspace=0.25)

    # left: a_star versus period
    ax = fig.add_subplot(gs[0, 0])
    ax.axvspan(1e-3, pmin, color='0.85', zorder=0, label=f'not searched (P < {pmin:g} d)', gid='guide')
    ax.axvspan(pmax, 1e7, color='0.85', zorder=0, gid='guide')
    ax.axvline(stack.span, color='0.4', ls=':', lw=2, label=f'DR4 time span ({stack.span:.0f} d)', gid='guide')
    ax.axhline(sig, color='C2', ls='--', lw=2, label=f'median per-transit error ({sig*1e3:.0f} $\\mu$as)')
    for k, r in enumerate(rows):
        f = r['found']
        trend = r.get('role') == 'trend'
        if trend and r['P_true'] > pmax and not f:     # beyond the searched periods: listed, not drawn
            ax.plot([], [], 's', ms=14, mfc='none', mec='k', mew=2.5,
                    label=(f"trend companion (not a target): P = {r['P_true']/365.25:.0f} yr,\n"
                           f"beyond the searched periods (not drawn)"))
            continue
        ax.plot(r['P_true'], r['a_star_true_mas'], 's' if trend else '^' if real else 'o', ms=20, mfc='none',
                mec='k', mew=2.5, zorder=4,
                label=('trend companion (reproduces the RV trend; not a target)' if trend else None
                       if r is not targets[0] else
                       'known companion (RV reference fit): minimum size (sin i = 1)' if real else
                       'known companion (injected; from the RV fit)'))
        ax.annotate('trend companion' if trend else
                    f"{sd._pretty(r['name'])}\n{'recovered' if f else 'not recovered'}",
                    (r['P_true'], r['a_star_true_mas']), xytext=(16, 8), textcoords='offset points',
                    fontsize=17, color='C0' if f else 'C3', va='bottom')
        if f:
            ax.annotate('', (f['P_d'], f['a_star_mas']), (r['P_true'], r['a_star_true_mas']),
                        arrowprops=dict(arrowstyle='-', color='C0', lw=1.5))
    fx = [r['found'] for r in rows if r['found']]
    if fx:
        ax.plot([f['P_d'] for f in fx], [f['a_star_mas'] for f in fx], '*', color='C0', ms=22, zorder=5,
                label='blindly recovered from DR4 astrometry alone')
    if s['spurious']:
        ax.plot([f['P_d'] for f in s['spurious']], [f['a_star_mas'] for f in s['spurious']], 'X', color='C3',
                ms=18, zorder=5, label='spurious detection (no known companion)')
    drawn = [r for r in rows if not (r.get('role') == 'trend' and r['P_true'] > pmax and not r['found'])]
    allP = [r['P_true'] for r in drawn] + [f['P_d'] for f in fx + s['spurious']] + [pmin, pmax]
    alla = [r['a_star_true_mas'] for r in drawn] + [f['a_star_mas'] for f in fx + s['spurious']] + [sig]
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(min(allP)/2.5, max(allP)*2.5)
    ax.set_ylim(min(alla)/10, max(alla)*10)
    ax.set_xlabel('period (d)')
    ax.set_ylabel("star's astrometric semi-major axis (mas)")
    ax.set_title(f"Known vs recovered: {n_found} of {len(targets)} known companions recovered, "
                 f"{len(s['spurious'])} spurious", fontsize=20)
    ax.plot([], [], ' ', label=f"search's final model: {FINAL[s.get('trend', 0)]}")
    legs = [(ax, dict(fontsize=14, markerscale=0.6))]

    # right: sky orbits of matched companions
    ax2 = fig.add_subplot(gs[0, 1])
    for k, r in enumerate(rows):
        f = r['found']
        if not f:
            continue
        c = comps[r['name']]
        if not real:
            tt = np.linspace(0, c['rv_based']['P_d'], 3000) + stack.t.min()
            x, y = sd.companion_sky(tt, c)
            ax2.plot(x, y, '--', color=f'C{k}', lw=2.5, label=f"{sd._pretty(r['name'])}: injected orbit")
        A, B, F, G = orbit.ti_from_elements(f['a_star_mas'], np.radians(f['inc_deg']),
                                            np.radians(f['omega_deg']), np.radians(f['Omega_deg']))
        tf = np.linspace(0, f['P_d'], 3000) + stack.t.min()
        X, Y = orbit.xy(orbit.mean_anomaly(tf, f['P_d'], np.radians(f['M0_deg']), stack.tref), f['e'])
        ax2.plot(B*X + G*Y, A*X + F*Y, '-', color=f'C{k}', lw=1.5, label=f"{sd._pretty(r['name'])}: recovered orbit")
    ax2.plot(0, 0, '+', color='k', ms=16, mew=2, label='barycentre')
    figtools.equal_with_headroom(ax2)
    ax2.set_xlabel(r'$\Delta\alpha*$ (mas)')
    ax2.set_ylabel(r'$\Delta\delta$ (mas)')
    ax2.set_title("The star's orbit on the sky", fontsize=20)
    legs.append((ax2, dict(fontsize=13)))

    # middle: the data the search fits (along-scan position per transit) and
    # its final model; position, proper motion and parallax (fitted) removed
    al_panels(fig, gs[1, 0], gs[1, 1], stack, s, legs)

    # bottom: element table
    ax3 = fig.add_subplot(gs[2, :])
    ax3.axis('off')
    head = ['companion', 'P (d)', 'e', "star's a (mas)", 'i (deg)', r'$\omega_\star$ (deg)', r'$\Omega$ (deg)']
    cells, colors = [], []
    for r in rows:
        c, f = comps[r['name']], r['found']
        tr = [c['rv_based']['P_d'], c['rv_based']['e'], c['derived']['a_star_mas'], c['random']['inc_deg'],
              c['rv_based']['omega_star_deg'] % 360, c['random']['Omega_deg'] % 360]
        trend = r.get('role') == 'trend'
        cells.append(['trend companion*' if trend else sd._pretty(r['name'])
                      + (' (RV fit)' if real else ' (injected)'), f'{tr[0]:.2f}', f'{tr[1]:.3f}',
                      f'> {tr[2]:.3g}' if real else f'{tr[2]:.3g}', '-' if real else f'{tr[3]:.1f}',
                      '-' if real else f'{tr[4]:.1f}', '-' if real else f'{tr[5]:.1f}'])
        colors.append(['w']*7)
        if f:
            w, Om = f['omega_deg'], f['Omega_deg']
            if not real and abs(_angle_diff(Om, tr[5])) > 90:          # the (omega, Omega) + 180 deg twin: same sky orbit
                w, Om = (w + 180) % 360, (Om + 180) % 360
            cells.append(['   recovered', f"{f['P_d']:.2f} ({f['P_d']/tr[0] - 1:+.1%})", f"{f['e']:.3f}",
                          f"{f['a_star_mas']:.3g}" if real else
                          f"{f['a_star_mas']:.3g} ({f['a_star_mas']/tr[2] - 1:+.1%})", f"{f['inc_deg']:.1f}",
                          f'{w:.1f}' if real else f'{w:.1f} ({_angle_diff(w, tr[4]):+.1f})',
                          f'{Om:.1f}' if real else f'{Om:.1f} ({_angle_diff(Om, tr[5]):+.1f})'])
            colors.append(['#dbe9f6']*7)
        elif trend:
            colors[-1] = ['0.93']*7                         # its handling is in the title (trend terms)
        else:
            cells.append(['   not recovered'] + ['-']*6)
            colors.append(['#f8dcdc']*7)
    for f in s['spurious']:
        cells.append(['spurious', f"{f['P_d']:.2f}", f"{f['e']:.3f}", f"{f['a_star_mas']:.3g}", f"{f['inc_deg']:.1f}",
                      f"{f['omega_deg']:.1f}", f"{f['Omega_deg']:.1f}"])
        colors.append(['#f8dcdc']*7)
    tab = ax3.table(cellText=cells, colLabels=head, cellColours=colors, loc='upper center', cellLoc='center')
    tab.auto_set_font_size(False)
    tab.set_fontsize(15)
    tab.scale(1, 2.2)
    title = ('Orbit elements: injected vs recovered (differences in brackets; recovered angles shown on the '
             r'($\omega$, $\Omega$) or ($\omega$+180, $\Omega$+180) branch nearer the truth: same sky orbit)')
    if real:
        title = ("Orbit elements: RV reference fit vs recovered (difference in period in brackets). The RVs give "
                 "P and e, and a minimum star's a (sin i = 1); they do not give i or $\\Omega$")
    if any(r.get('role') == 'trend' for r in rows):
        title += ('\n*Trend companion: injected to reproduce the RV trend; not a search target. The search models '
                  'long-term motion with trend terms: ' + trend_summary(s))
    ax3.set_title(title, fontsize=15)

    for a_, kw in legs:
        figtools.legend_clear(a_, **kw)
    figtools.check_legends(fig)
    fig.suptitle(f"{s['label']} ({stem}): blind search of {'real (pre-release)' if real else 'synthetic'} DR4 astrometry, {s['n_transits']} transits; "
                 f"M = {cfg['M']}, FAP {cfg['fap']:g}, match within {cfg['match_tol']:.0%} in period; "
                 f"final model: {('no trend', 'acceleration', 'acceleration + jerk')[s.get('trend', 0)]}; "
                 f"code {s['code_version']}", fontsize=19, y=0.95)
    out = os.path.join(RESULTS, stem, f'{stem}_summary.png')
    fig.savefig(out, dpi=200, bbox_inches='tight')
    plt.close(fig)
    return out


def redraw(system=None):
    import plots
    import synthetic_dr4
    cfg = config()
    for name, label, seed, stem in datasets(cfg, system):
        stack, _ = load(stem)
        stack = stack.with_jitter_prior(run_jitter_prior(stem))
        out = os.path.join(RESULTS, stem)
        k = 1
        while os.path.exists(os.path.join(out, f'step{k}.npz')):
            print('wrote', plots.redraw_step(stack, os.path.join(out, f'step{k}.npz'),
                                             os.path.join(out, f'{stem}_step{k}.png')))
            k += 1
        if os.path.exists(os.path.join(out, 'summary.json')):
            print('wrote', summary_figure(stem))
        if SET == 'benchmarks':                # census truths have no reference fit to draw
            synthetic_dr4.redraw(name, seed)


def generate(system=None, seed=None, task=0, ntasks=1):
    import synthetic_dr4
    cfg = config()
    todo = ([(system, None, seed, f'{system}_seed{seed}')] if system and seed is not None
            else datasets(cfg, system)[task::ntasks])
    for name, _, k, stem in todo:
        if os.path.exists(os.path.join(BENCH, f'{stem}_truth.json')):
            print(f'{stem}: exists (frozen), skipped')
            continue
        if SET in ('census', 'fitset'):
            import census_synthetic
            census_synthetic.make_census_system(name, k, which=SET)
            continue
        synthetic_dr4.make_system(name, k)
        if seed is not None and k not in next(s['seeds'] for s in cfg['system'] if s['name'] == name):
            print(f'add seed {k} to {name} in {CONFIG}')


def _summaries(cfg):
    out = {}
    for _, _, _, stem in datasets(cfg):
        p = os.path.join(RESULTS, stem, 'summary.json')
        if os.path.exists(p):
            out[stem] = json.load(open(p))
    return out


def compare(update=False):
    cfg = config()
    cur = _summaries(cfg)
    if update:
        json.dump(cur, open(REFERENCE, 'w'), indent=1, default=float)
        print(f'reference updated: {sorted(cur)} -> {REFERENCE}')
        return
    ref = json.load(open(REFERENCE)) if os.path.exists(REFERENCE) else {}

    def cell(f):
        return 'missed' if f is None else f"P {f['P_d']:.1f}, a {f['a_star_mas']:.3g}, e {f['e']:.2f}"
    for stem in sorted(set(cur) | set(ref)):
        c, r = cur.get(stem), ref.get(stem)
        head = (f"{stem}: reference {r['code_version']} ({r['date']})" if r else f'{stem}: no reference')
        head += f" | current {c['code_version']} ({c['date']})" if c else ' | not run'
        print(head)
        rows_c = {x['name']: x for x in c['companions']} if c else {}
        rows_r = {x['name']: x for x in r['companions']} if r else {}
        for nm in list(dict.fromkeys(list(rows_r) + list(rows_c))):
            x = rows_c.get(nm) or rows_r.get(nm)
            if x.get('role') == 'trend':                     # not a target: its signal goes to trend terms
                print(f"  trend terms: ref {FINAL[r.get('trend', 0)] if r else '-'} | "
                      f"now {FINAL[c.get('trend', 0)] if c else '-'}")
                continue
            fr, fc = (rows_r.get(nm) or {}).get('found'), (rows_c.get(nm) or {}).get('found')
            changed = (fr is None) != (fc is None) or (fr and fc and abs(fc['P_d']/fr['P_d'] - 1) > 0.01)
            print(f"  {nm:12s} truth P {x['P_true']:.1f}, a {x['a_star_true_mas']:.3g} | "
                  f"ref {cell(fr) if r else '-':32s} | now {cell(fc) if c else '-':32s}"
                  + ('  CHANGED' if changed and r and c else ''))
        ns = (len(r['spurious']) if r else None, len(c['spurious']) if c else None)
        print(f'  spurious detections: reference {ns[0]}, current {ns[1]}'
              + ('  CHANGED' if None not in ns and ns[0] != ns[1] else ''))


def selftest():
    import search
    cfg = config()
    for name, _, k, stem in datasets(cfg):
        for suf in ('.csv', '_noplanet.csv', '_truth.json'):
            assert os.path.exists(os.path.join(BENCH, stem + suf)), stem + suf
    stack, truth = load(datasets(cfg)[0][3])
    assert stack.n > 0 and truth['companions']
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        rec = dict(step=1, method='sim', peak=1.0, P=100.0, thr=0.5, thr_sd=0.1, detected=True, matched=None,
                   spurious=False, n_fake_ge=0, jitter=0.0, time=0.0, dbic=np.zeros(5),
                   known_before=[], known_after=[(100.0, 0.1, 0.2)])
        sim = dict(maxima=np.arange(3.0), loc=0.0, scale=1.0, jitter2=np.zeros(1), examples=[np.ones(5)],
                   thr={1e-3: 2.0}, thr_sd={1e-3: 0.1})
        p = search.save_step(d, rec, np.arange(5.0), sim, dict(pmin=1, pmax=5, fap=1e-3, label='t', truth=[],
                                                                truth_label='x'))
        dec, meta, a, s = search.load_step(p)
        assert dec['detected'] and a['known_after'] == [(100.0, 0.1, 0.2)] and s['thr'][1e-3] == 2.0
    print(f'benchmark.py test passed: {len(datasets(cfg))} dataset(s) listed and present')


if __name__ == '__main__':
    args = sys.argv[1:]
    opt = lambda k: args[args.index(k) + 1] if k in args else None   # noqa: E731
    task = int(opt('--task') or os.environ.get('SLURM_ARRAY_TASK_ID', 0))
    ntasks = int(opt('--ntasks') or 1)
    if opt('--set'):                                    # before --out: the set sets the default results folder
        use_set(opt('--set'))
    if opt('--out'):                                    # results folder (e.g. on cluster scratch)
        RESULTS = os.path.abspath(opt('--out'))
    if '--no-figures' in args:
        FIGURES = False
    over = {k: int(opt(f)) for k, f in (('M', '--M'), ('max_companions', '--max-companions')) if opt(f)}
    if '--test' in args:
        selftest()
    elif 'run' in args:
        run(opt('--system'), task, ntasks, '--resume' in args, int(opt('--cpus') or 0) or None, over)
    elif 'redraw' in args:
        redraw(opt('--system'))
    elif 'generate' in args:
        generate(opt('--system'), int(opt('--seed')) if opt('--seed') else None, task, ntasks)
    elif 'compare' in args:
        compare('--update-reference' in args)
    else:
        print(__doc__)
