"""Injection/recovery for the survey completeness map (plan: "Gaia DR4 completeness map",
Judah, 2026-12-02). One synthetic companion at a time is added to a fit-set star's
epoch astrometry and the full blind search (validation/dr4_search.py settings) is run.

Design: every star gets 9 injections, one in each square of a 3x3 grid in
  log P    20 - 4000 d     (bands 20-117, 117-684, 684-4000 d)
  log S/N  0.1 - 30        (bands 0.1-0.67, 0.67-4.5, 4.5-30)
at a uniform random point (in log) inside its square, so star identity is independent of
position and every star contributes equally to every region. S/N = a_star / sigma_FOV
(the projected SNR: a_star = the star's photocentre semi-major
axis, sigma_FOV = census per-transit precision), so the injected signal needs only the
star's sigma_FOV; mass follows later from parallax and host mass (recorded here).
Orbit: e ~ Beta(0.867, 3.03) (Kipping 2013) capped at 0.95; cos i uniform in [-1, 1];
omega, Omega, M0 (at J2016.0) uniform.

Data (--kind):
  real      the star's real DR4 epoch file (<DR4_DIR>/<source_id>.csv): the injected
            signal is added to every CCD centroid. Known companions stay in the data; an
            injection whose period lies within the match tolerance of a known companion
            (published, resonant or context) is redrawn inside its square.
  gaiamock  the star's synthetic no-companion file (synthetic/benchmarks/census/
            <name>_seed<k>_noplanet.csv, k = 1 + injection index mod 5): gaiamock cadence
            and noise, same injections, for comparison.
Scoring: every detection goes to the nearest (|log P ratio|) of the injected and known
companions; the injection is recovered if a detection assigned to it lies within the match
tolerance (25%), as in the real-data and synthetic runs.

Outputs (<OUT>/<kind>/<name>/inj<k>.json, not in git): the injection, the star, the
detections and the result. Done injections are skipped, so a rerun resumes.

Usage:
  python -I validation/inject_dr4.py --kind real|gaiamock --out OUT [--dr4-dir DIR]
         [--systems A B ...] [--task I --ntasks N] [--cpus C] [--M M] [--max-companions K]
  python -I validation/inject_dr4.py --plan      list the 9 injections of the first 2 stars
"""
import argparse
import datetime
import json
import os
import sys
import tempfile
import time
import zlib

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')

import numpy as np    # noqa: E402
import pandas as pd   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for d in ('blind_search', 'validation', 'sample'):
    sys.path.insert(0, os.path.join(ROOT, d))
import common       # noqa: E402
import dr4_search   # noqa: E402
import orbit        # noqa: E402

P_EDGES = np.logspace(np.log10(20), np.log10(4000), 4)       # d
SNR_EDGES = np.logspace(np.log10(0.1), np.log10(30), 4)
N_INJ = 9
E_BETA, E_MAX = (0.867, 3.03), 0.95
J2016_MJD = 57388.5
DESIGN_SEED = 20261202
CENSUS = os.path.join(ROOT, 'sample', 'census_table.csv')
GAIAMOCK_DIR = os.path.join(ROOT, 'synthetic', 'benchmarks', 'census')


def stars():
    """Fit-set stars: source_id, name, sigma_FOV (uas), parallax (mas), host mass."""
    tab = dr4_search.systems_table()
    c = pd.read_csv(CENSUS, dtype={'source_id': str}, low_memory=False)
    c['sid'] = c.source_id.str.split('.').str[0]
    h = c.groupby('sid').agg(sigma_fov_uas=('sigma_fov_uas', 'median'), st_mass=('st_mass', 'median'),
                             dist_pc=('dist_pc', 'median'), parallax=('parallax', 'median'))
    tab = tab.join(h, on='source_id')
    return tab[np.isfinite(tab.sigma_fov_uas)]            # 6 fit-set stars have no sigma_FOV (2026-12-02)


def plan(source_id):
    """The star's 9 injections (deterministic in source_id): one per (P band, S/N band)."""
    rng = np.random.default_rng([DESIGN_SEED, zlib.crc32(source_id.encode())])
    out = []
    for k in range(N_INJ):
        ip, isn = divmod(k, 3)
        lp = rng.uniform(np.log10(P_EDGES[ip]), np.log10(P_EDGES[ip + 1]))
        ls = rng.uniform(np.log10(SNR_EDGES[isn]), np.log10(SNR_EDGES[isn + 1]))
        out.append(dict(k=k, p_band=ip, snr_band=isn, P_d=10**lp, snr=10**ls,
                        e=float(min(rng.beta(*E_BETA), E_MAX)), inc_deg=float(np.degrees(np.arccos(rng.uniform(-1, 1)))),
                        omega_deg=float(rng.uniform(0, 360)), Omega_deg=float(rng.uniform(0, 360)),
                        M0_deg=float(rng.uniform(0, 360)), redraw_u=rng.uniform(size=(50, 1)).ravel().tolist()))
    return out


def avoid_known(inj, known_P, tol):
    """Redraw P inside its band (pre-drawn uniforms, so deterministic) while it lies within
    tol of a known companion's period."""
    lo, hi = np.log10(P_EDGES[inj['p_band']]), np.log10(P_EDGES[inj['p_band'] + 1])
    near = lambda P: any(abs(P/Pk - 1) < tol or abs(Pk/P - 1) < tol for Pk in known_P)   # noqa: E731
    n = 0
    for u in [None] + inj['redraw_u']:
        if u is not None:
            inj['P_d'] = 10**(lo + u*(hi - lo))
            n += 1
        if not near(inj['P_d']):
            break
    inj['n_redraws'] = n
    inj['near_known'] = near(inj['P_d'])
    return inj


def signal_al(t, psi_rad, inj, a_mas):
    """Along-scan offset (mas) of the star's photocentre due to the injected companion."""
    A, B, F, G = orbit.ti_from_elements(a_mas, np.radians(inj['inc_deg']), np.radians(inj['omega_deg']),
                                        np.radians(inj['Omega_deg']))
    M = orbit.mean_anomaly(t, inj['P_d'], np.radians(inj['M0_deg']), J2016_MJD)
    X, Y = orbit.xy(M, inj['e'])
    return (B*X + G*Y)*np.sin(psi_rad) + (A*X + F*Y)*np.cos(psi_rad)


def assign(found, inj_P, known_P, tol):
    """Detection matched to the injection: nearest target in |log P| is the injection and
    within tol."""
    targets = [inj_P] + list(known_P)
    best = None
    for f in found:
        d = [abs(np.log(f['P_d']/P)) for P in targets]
        j = int(np.argmin(d))
        if j == 0 and abs(f['P_d']/inj_P - 1) < tol and (best is None or d[0] < abs(np.log(best['P_d']/inj_P))):
            best = f
    return best


def run_one(star, inj, kind, base_path, out_path, s, executor):
    import data
    import model
    import search
    comps = dr4_search.published(star.source_id)
    known_P = [c['P_pub_d'] for c in comps] if kind == 'real' else []
    inj = avoid_known(dict(inj), known_P, s['match_tol'])
    inj.pop('redraw_u')
    a_mas = inj['snr']*star.sigma_fov_uas/1e3
    d = pd.read_csv(base_path, comment='#', index_col=0)
    d['centroid_pos_al'] = d.centroid_pos_al + signal_al(d.epoch.to_numpy(), np.radians(d.scan_pos_angle.to_numpy()),
                                                         inj, a_mas)
    with tempfile.NamedTemporaryFile('w', suffix='.csv', delete=False, dir=os.environ.get('TMPDIR')) as fh:
        tmp = fh.name
    try:
        d.to_csv(tmp)
        stack = model.Stack([data.load_gaia_dr4(tmp, seed=(int(star.source_id) + inj['k']) % 2**32)])
    finally:
        os.remove(tmp)
    t0 = time.time()
    res = search.run_search(stack, executor=executor, M=s['M'], fap=s['fap'], pmin=s['pmin_d'],
                            max_companions=s['max_companions'], truth=[inj['P_d']] + known_P,
                            tol=s['match_tol'], label=f'{star.name} inj{inj["k"]}', verbose=False,
                            e_max=s.get('e_max'), max_trend=s.get('max_trend', 0),
                            jitter_prior=common.JITTER_PRIOR[s['jitter_prior']])
    found = common.found_orbits(res['stack'], res['known'])
    hit = assign(found, inj['P_d'], known_P, s['match_tol'])
    # mass (true, M_J) for later conversion: alpha = plx * a_AU * M/(M*+M), a from Kepler's law
    m = np.nan
    plx = star.parallax if np.isfinite(star.parallax) else (1e3/star.dist_pc if np.isfinite(star.dist_pc) else np.nan)
    if np.isfinite(plx) and np.isfinite(star.st_mass):
        q = 1e-3                                                    # M/(M*+M), iterate
        for _ in range(50):
            a_au = ((inj['P_d']/365.25)**2*star.st_mass*(1 + q/(1 - q)))**(1/3)
            q = min(a_mas/(plx*a_au), 0.5)
        m = q/(1 - q)*star.st_mass*1047.57
    summ = dict(kind=kind, system=star.name, source_id=star.source_id, data=base_path,
                injection=dict(inj, a_star_mas=a_mas, mass_mj=float(m)),
                star=dict(sigma_fov_uas=float(star.sigma_fov_uas), parallax_mas=float(plx), st_mass=float(star.st_mass)),
                settings=s, code_version=common.code_version(), date=datetime.date.today().isoformat(),
                minutes=(time.time() - t0)/60, n_transits=int(stack.n), span_d=float(stack.span),
                known=[dict(name=c['name'], role=c['role'], P_pub_d=c['P_pub_d']) for c in comps],
                found=found, recovered=hit is not None, match=hit, trend=res['trend'])
    json.dump(summ, open(out_path, 'w'), indent=1, default=float)
    return summ


def base_file(kind, star, k, dr4_dir):
    if kind == 'real':
        return dr4_search.epoch_file(dr4_dir, star.source_id)
    return os.path.join(GAIAMOCK_DIR, f'{star.name}_seed{1 + k % 5}_noplanet.csv')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--kind', choices=('real', 'gaiamock'))
    ap.add_argument('--out'), ap.add_argument('--dr4-dir', default=os.environ.get('DR4_DIR'))
    ap.add_argument('--systems', nargs='*')
    ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
    ap.add_argument('--ntasks', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_COUNT', 1)))
    ap.add_argument('--cpus', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', 0)) or None)
    ap.add_argument('--M', type=int), ap.add_argument('--max-companions', type=int)
    ap.add_argument('--count', action='store_true', help='print the number of injections with input data')
    ap.add_argument('--plan', action='store_true')
    a = ap.parse_args()
    tab = stars()
    if a.plan:
        for r in tab.head(2).itertuples():
            print(r.name, r.source_id, f'sigma_FOV {r.sigma_fov_uas:.1f} uas')
            for i in plan(r.source_id):
                print(f"  k={i['k']} band P{i['p_band']} S{i['snr_band']}: P {i['P_d']:7.1f} d, S/N {i['snr']:6.2f}, "
                      f"e {i['e']:.2f}, i {i['inc_deg']:5.1f}")
        return
    s = common.search_config()
    s.update({k: v for k, v in (('M', a.M), ('max_companions', a.max_companions)) if v})
    if a.systems:
        want = {x.replace('-', '').replace(' ', '') for x in a.systems}
        tab = tab[tab.name.str.replace('-', '').str.replace(' ', '').isin(want) | tab.source_id.isin(want)]
    items = [(r, i) for r in tab.itertuples() for i in plan(r.source_id)
             if os.path.exists(base_file(a.kind, r, i['k'], a.dr4_dir))]
    if a.count:
        print(len(items))
        return
    items = items[a.task::a.ntasks]
    root = os.path.join(a.out, a.kind)
    from concurrent.futures import ProcessPoolExecutor
    ncpu = a.cpus or max(1, (os.cpu_count() or 2) - 1)
    print(f'{a.kind} task {a.task}/{a.ntasks}: {len(items)} injections, {ncpu} worker processes', flush=True)
    with ProcessPoolExecutor(ncpu) as ex:
        for r, i in items:
            out = os.path.join(root, r.name, f"inj{i['k']}.json")
            if os.path.exists(out):
                continue
            os.makedirs(os.path.dirname(out), exist_ok=True)
            try:
                summ = run_one(r, i, a.kind, base_file(a.kind, r, i['k'], a.dr4_dir), out, s, ex)
                print(f"{r.name} inj{i['k']}: P {i['P_d']:.0f} d S/N {i['snr']:.2f} -> "
                      f"{'recovered' if summ['recovered'] else 'missed'} ({summ['minutes']:.2f} min)", flush=True)
            except Exception as err:                       # log and go on
                print(f"{r.name} inj{i['k']}: ERROR {err!r}", flush=True)


if __name__ == '__main__':
    main()
