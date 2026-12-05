"""Acceleration consistency check (Judah, 2026-12-04): can a known companion have produced
the astrometric trend (acceleration) that the blind search kept for its system?

For every system of a real DR4 run (validation/dr4_search.py) with a trend, and every
known companion there (scored, resonance-flagged, or removed by a census cut: 'context',
elements from sample/census_cut_companions.csv), so that an unscored companion can win
the trend (e.g. HD 28185 c, 9090 d, cut by the census, explains the trend better than
HD 28185 b, 386 d):

  measured    refit the search's final model (same data, jitter prior, trend order and
              detected orbits; plots.redraw_orbits) and read the acceleration at the
              channel's mean epoch, a = 2 x (acc_ra, acc_dec) coefficients (mas/yr^2), with
              its 2x2 covariance from the weighted least squares at the fitted jitter.
  predicted   simulate the companion's along-scan photocentre signal at the real transit
              times and scan angles and fit it with the same design matrix and weights, for
              NDRAW orientations: cos i uniform (sin i >= SINI_MIN), Omega uniform; P, e,
              omega, Tp and the mass from the stage-1 catalog (M = M sin i / sin i for
              'M sin i' entries; 'true mass' entries keep their mass). Missing e -> 0;
              missing omega or Tp -> uniform. Dark companion: alpha = parallax x a x
              M_c/(M_* + M_c). Each draw gives |a_pred| and the companion's orbit signal
              left after the final model (chi2_res = |(I - H) y/sigma|^2).
  undetected  a draw is allowed only if its orbit would have stayed below the search's
              detection threshold: chi2_res - 5 ln N <= the last search step's Delta-BIC
              threshold (periodogram._delta_bic_one penalty). A companion massive enough
              to cause the trend would otherwise have been found as an orbit; this is what
              rules out short-period companions (they can match a trend only when nearly
              face-on and massive, and then their orbit is obvious).
  consistent  p = fraction of draws that are undetected AND have |a_pred| within
              NSIG sigma + REL_TOL |a_meas| of |a_meas| (sigma = the measured magnitude's
              error) is >= P_MIN. Only magnitudes are compared: with Omega free, the
              fitted acceleration vector rotates with the orbit (every column pair of the
              design is rotation-symmetric), so any direction is reachable. If several
              companions are consistent, scoring credits the one with the largest p.

Output: <RESULTS_DIR>/accel_check.csv, one row per tested companion (system, name, P_d,
a_meas, a_err, chi2_meas, f_undetected, q01/q50/q99 of |a_pred| over undetected draws, p,
consistent, log_ratio = log10(|a_meas|/q50)).
scoring.score_system reads it (via load()) to credit trends.

Injections (--inject INJ_DIR, a validation/inject_dr4.py --kind real run; Judah, 2026-12-05):
the injected orbit is known exactly, so no orientation sampling is needed. An injection
missed as an orbit, in a search that kept a trend, counts as an acceleration if the
injected orbit's own contribution to the fitted acceleration is significant:
a_inj = the final model's acceleration fitted to the injected signal alone (at the transit
times, scan angles and weights of the fit; least squares is linear, so this is exactly the
injection's share of the measured acceleration), chi2_inj = a_inj^T C^-1 a_inj >= the
chi^2 (2 dof) quantile at the search's false-alarm probability (settings 'fap'). A trend
from the star's own known companions alone therefore earns no credit.
Output: <INJ_DIR>/real/accel_check_injections.csv (system, k, trend, chi2_inj, chi2_thr,
accel).

Usage: python -I validation/accel_check.py RESULTS_DIR [--ndraw 2000]
       python -I validation/accel_check.py --inject INJ_DIR [--cpus 32]
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'blind_search'))
import orbit  # noqa: E402

NDRAW = 2000
SINI_MIN = 0.1
NSIG = 2.0
Q = (1, 99)
REL_TOL = 0.1
P_MIN = 0.01
OUT_NAME = 'accel_check.csv'


def final_model(s):
    """Stack, design matrix and per-row total errors of the search's final model."""
    import data
    import model
    stack = model.Stack([data.load_gaia_dr4(s['data'], seed=int(s['source_id']) % 2**32)],
                        jitter_prior='pairs' if s['settings'].get('jitter_prior') == 'pairs' else None)
    stack = stack.with_trend(s['trend'])
    X = stack.design([(f['P_d'], f['e'], np.radians(f['M0_deg'])) for f in s['found']])
    coef, _, _, s2 = stack.fit_free_jitter(X)
    sig = np.sqrt(stack.err**2 + s2[stack.chan])
    idx = [next(i for i, n in enumerate(stack.baseline_names) if n.endswith(k)) for k in (':acc_ra', ':acc_dec')]
    return stack, X, sig, coef, idx


def measured(X, sig, coef, idx):
    Xw = X/sig[:, None]
    C = np.linalg.pinv(Xw.T @ Xw)[np.ix_(idx, idx)]*4          # covariance of a = 2 x coef
    a = 2*coef[idx]
    mag = float(np.hypot(*a))
    err = float(np.sqrt(a @ C @ a)/mag) if mag > 0 else float(np.sqrt(np.trace(C)/2))
    return a, mag, err, float(a @ np.linalg.solve(C, a))


def predicted(stack, X, sig, idx, c, plx_mas, mstar, rng, ndraw=NDRAW):
    """|a_pred| (mas/yr^2) and the orbit residual chi2 for ndraw orientations of companion
    c (catalog row)."""
    P = float(c.period_d)
    e = float(c.pl_orbeccen) if np.isfinite(c.pl_orbeccen) else 0.0
    cosi = rng.uniform(-1, 1, ndraw)
    sini = np.sqrt(1 - cosi**2)
    keep = sini >= SINI_MIN
    while not keep.all():                                        # redraw below the sin i floor
        cosi[~keep] = rng.uniform(-1, 1, (~keep).sum())
        sini = np.sqrt(1 - cosi**2)
        keep = sini >= SINI_MIN
    inc = np.arccos(cosi)
    Om = rng.uniform(0, 2*np.pi, ndraw)
    om = np.full(ndraw, np.radians(c.omega_deg)) if np.isfinite(c.omega_deg) else rng.uniform(0, 2*np.pi, ndraw)
    msini = str(c.mass_type).lower().replace(' ', '') == 'msini'
    mc = c.mass_mj/1047.57/(sini if msini else 1.0)            # Msun
    a_au = ((mstar + mc)*(P/365.25)**2)**(1/3)
    alpha = plx_mas*a_au*mc/(mstar + mc)                        # photocentre semi-major axis (mas)
    if np.isfinite(c.Tp_bjd_tdb):
        M0 = np.full(ndraw, 2*np.pi*(stack.tref - (c.Tp_bjd_tdb - 2400000.5))/P)
    else:
        M0 = rng.uniform(0, 2*np.pi, ndraw)
    Mt = orbit.mean_anomaly(stack.t[None, :], P, M0[:, None], stack.tref)
    Xo, Yo = orbit.xy(Mt, e)                                    # (ndraw, N)
    A, B, F, G = orbit.ti_from_elements(alpha, inc, om, Om)
    y = ((B[:, None]*Xo + G[:, None]*Yo)*stack.sinpsi + (A[:, None]*Xo + F[:, None]*Yo)*stack.cospsi)
    Xw, yw = X/sig[:, None], (y/sig).T
    sol = np.linalg.lstsq(Xw, yw, rcond=1e-12)[0]              # (k, ndraw)
    chi2_res = np.sum((yw - Xw @ sol)**2, axis=0)
    return 2*np.hypot(sol[idx[0]], sol[idx[1]]), chi2_res


def check_system(path, cat, ndraw=NDRAW):
    s = json.load(open(path))
    if not s['trend']:
        return []
    ## all known companions, period-matched or not (a period match failing the amplitude cut
    ## is scored missed); scoring decides which may take the credit
    test = [c for c in s['companions'] if c['name'] in cat.index]
    if not test:
        return []
    stack, X, sig, coef, idx = final_model(s)
    a, mag, err, chi2 = measured(X, sig, coef, idx)
    rng = np.random.default_rng(int(s['source_id']) % 2**32)
    thr = s['steps'][-1]['thr'] if s['steps'] else np.inf
    pen = 5*np.log(stack.n)                                     # 1 + 4 astrometric parameters
    rows = []
    for c in test:
        k = cat.loc[c['name']]
        plx = k.parallax if np.isfinite(k.parallax) else 1000/k.dist_pc
        ap, chi2_res = predicted(stack, X, sig, idx, k, plx, k.st_mass, rng, ndraw)
        und = chi2_res - pen <= thr
        match = np.abs(ap - mag) <= NSIG*err + REL_TOL*mag
        p = float(np.mean(und & match))
        q1, q50, q99 = np.percentile(ap[und], [Q[0], 50, Q[1]]) if und.any() else (np.nan,)*3
        rows.append(dict(system=s['system'], name=c['name'], role=c['role'], P_d=float(k.period_d), span_d=s['span_d'],
                         trend=s['trend'], a_meas=mag, a_err=err, chi2_meas=chi2, f_undetected=float(und.mean()),
                         q01=q1, q50=q50, q99=q99, p=p, consistent=p >= P_MIN,
                         log_ratio=float(np.log10(mag/q50)) if q50 > 0 else np.inf))
    return rows


def check_injection(path):
    """One inject_dr4 inj<k>.json -> dict (or None if no trend, or detected as an orbit)."""
    import tempfile
    from scipy.stats import chi2 as chi2_dist
    import data
    import model
    sys.path.insert(0, os.path.join(ROOT, 'validation'))
    import inject_dr4
    import scoring
    s = json.load(open(path))
    row = dict(system=s['system'], k=s['injection']['k'], trend=s['trend'], chi2_inj=np.nan, chi2_thr=np.nan,
               accel=False)
    if not s['trend'] or scoring.score_injection(s):
        return row
    inj = s['injection']
    d = pd.read_csv(s['data'], comment='#', index_col=0)
    d['centroid_pos_al'] = d.centroid_pos_al + inject_dr4.signal_al(
        d.epoch.to_numpy(), np.radians(d.scan_pos_angle.to_numpy()), inj, inj['a_star_mas'])
    with tempfile.NamedTemporaryFile('w', suffix='.csv', delete=False,
                                     dir=os.environ.get('TMPDIR') or None) as fh:
        tmp = fh.name
    try:
        d.to_csv(tmp)
        stack = model.Stack([data.load_gaia_dr4(tmp, seed=(int(s['source_id']) + inj['k']) % 2**32)],
                            jitter_prior='pairs' if s['settings'].get('jitter_prior') == 'pairs' else None)
    finally:
        os.remove(tmp)
    stack = stack.with_trend(s['trend'])
    X = stack.design([(f['P_d'], f['e'], np.radians(f['M0_deg'])) for f in s['found']])
    _, _, _, s2 = stack.fit_free_jitter(X)
    sig = np.sqrt(stack.err**2 + s2[stack.chan])
    idx = [next(i for i, n in enumerate(stack.baseline_names) if n.endswith(k)) for k in (':acc_ra', ':acc_dec')]
    psi = np.arctan2(stack.sinpsi, stack.cospsi)
    y = inject_dr4.signal_al(stack.t, psi, inj, inj['a_star_mas'])
    Xw = X/sig[:, None]
    a = 2*np.linalg.lstsq(Xw, y/sig, rcond=1e-12)[0][idx]
    C = np.linalg.pinv(Xw.T @ Xw)[np.ix_(idx, idx)]*4
    row['chi2_inj'] = float(a @ np.linalg.solve(C, a))
    row['chi2_thr'] = float(chi2_dist.isf(s['settings']['fap'], 2))
    row['accel'] = row['chi2_inj'] >= row['chi2_thr']
    return row


def load_injections(inj_dir):
    """{(system, k): accel bool} from <inj_dir>/real/accel_check_injections.csv, or None."""
    p = os.path.join(inj_dir, 'real', 'accel_check_injections.csv')
    if not os.path.exists(p):
        return None
    t = pd.read_csv(p)
    return {(r.system, int(r.k)): bool(r.accel) for r in t.itertuples()}


def main_inject(inj_dir, cpus):
    from concurrent.futures import ProcessPoolExecutor
    paths = sorted(glob.glob(os.path.join(inj_dir, 'real', '*', 'inj*.json')))
    with ProcessPoolExecutor(cpus) as ex:
        rows = list(ex.map(check_injection, paths, chunksize=8))
    t = pd.DataFrame(rows)
    out = os.path.join(inj_dir, 'real', 'accel_check_injections.csv')
    t.to_csv(out, index=False)
    print(f'{len(t)} injections, {int((t.trend > 0).sum())} with a trend, {int(t.accel.sum())} credited as accelerations')
    print(out)


def load(res_dir):
    """{companion name: row dict} from <res_dir>/accel_check.csv, or None if not run."""
    p = os.path.join(res_dir, OUT_NAME)
    if not os.path.exists(p):
        return None
    return pd.read_csv(p).set_index('name').to_dict('index')


def main():
    args = sys.argv[1:]
    if '--inject' in args:
        cpus = int(args[args.index('--cpus') + 1]) if '--cpus' in args else 32
        return main_inject(args[args.index('--inject') + 1], cpus)
    ndraw = NDRAW
    if '--ndraw' in args:
        j = args.index('--ndraw'); ndraw = int(args[j + 1]); del args[j:j + 2]
    res = args[0]
    cat = pd.concat([pd.read_csv(os.path.join(ROOT, 'sample', f)) for f in ('stage1_catalog.csv', 'census_cut_companions.csv')])
    cat = cat.drop_duplicates('pl_name').set_index('pl_name')
    rows = []
    for p in sorted(glob.glob(os.path.join(res, '*', 'summary.json'))):
        rows += check_system(p, cat, ndraw)
    t = pd.DataFrame(rows)
    out = os.path.join(res, OUT_NAME)
    t.to_csv(out, index=False)
    print(f'{t.system.nunique()} trend systems, {len(t)} companions tested, {int(t.consistent.sum())} consistent')
    print(out)


if __name__ == '__main__':
    main()
