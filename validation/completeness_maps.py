"""Survey completeness maps of the Gaia DR4 blind search (Judah, 2026-12-05): one four-panel
figure per input, replacing real_map_dr4.py and injection_map_dr4.py.

Inputs
  --real RESULTS_DIR   the known companions of a real DR4 blind-search run
                       (validation/dr4_search.py): every scored companion with P >= 20 d.
                       S/N = median forecast alpha/sigma_FOV at M = M sin i / 0.866 (census).
  --inject INJ_DIR     injection/recovery on the real DR4 epochs (validation/inject_dr4.py
                       --kind real): 9 synthetic orbits per star, one in each cell of a 3x3
                       grid in log P (20-4000 d) x log S/N (0.1-30); S/N = the injected
                       alpha/sigma_FOV (true mass). The stars' known companions stay in the data.
Detection (validation/scoring.py): orbit = period within 25% and a_star within 10x of
expected; acceleration = validation/accel_check.py (run it first: RESULTS_DIR for --real,
--inject INJ_DIR for --inject); missed otherwise.

Figure: columns = accelerations counted / not counted; top row = f(log P, log S/N), bottom
row = the same converted to (semi-major axis, mass) and averaged over the stars (Kepler's
law with host + companion mass; dark companion alpha = parallax x a x M_c/(M_* + M_c);
P < 20 d counts 0; cells where most stars are beyond the fit's period range are blank).
The companions (--real) or injections (--inject, smaller markers) are overlaid, coloured
by status.

Fit (each column separately): penalised logistic P-spline surface (tensor product of cubic
B-splines, second-difference penalty in each direction); spline segments per axis and
penalty weight chosen jointly by NFOLD-fold cross-validation grouped by star (held-out log
loss); NBOOT bootstrap resamples of the stars give the 68% bands saved with the map.
Bounds: --inject, the injection design (20-4000 d, S/N 0.1-30); --real, P from 20 d to the
larger of the companions' 99th percentile and the period at 10 AU for 75% of the stars,
S/N from the companions' 1st to 99th percentile (outside points take the edge value).

Outputs (validation/figures/, next to this script's folder):
  completeness_<kind>.png              the four panels
  completeness_<kind>.npz              per column: grids, f, 68% band, coefficients, bootstrap
                                       coefficients, CV choice and table, (a, M) map
  completeness_<kind>_am_<col>.npz     (a, M) cache, reused while fit, stars and grids match

Usage: python -I validation/completeness_maps.py --real RESULTS_DIR
       python -I validation/completeness_maps.py --inject INJ_DIR
"""
import argparse
import glob
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import BSpline

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'validation'))
sys.path.insert(0, os.path.join(ROOT, 'blind_search'))
import accel_check  # noqa: E402
import scoring  # noqa: E402

FIG = os.path.join(ROOT, 'validation', 'figures')
CAT = os.path.join(ROOT, 'sample', 'stage1_catalog.csv')
PMIN = 20.0
INJ_LP, INJ_LS = (np.log10(20), np.log10(4000)), (np.log10(0.1), np.log10(30))
NSEG_GRID = (3, 4, 5, 6, 8)
LAM_GRID = np.logspace(-2, 3, 11)
NFOLD, NBOOT = 5, 300
MJ_MSUN = 1/1047.57
A_AU = np.logspace(np.log10(0.03), np.log10(10), 160)
M_MJ = np.logspace(np.log10(0.1), np.log10(1000), 160)
LEG = dict(frameon=True, facecolor='white', framealpha=0.9, edgecolor='0.6')
BLUE, ORANGE, GREEN = '#2a6fdb', '#d9480f', '#2f9e44'
COLS = (('accel', True, 'accelerations counted'), ('noaccel', False, 'accelerations not counted'))


# ---------------------------------------------------------------- inputs

def load_real(res_dir):
    """Scored companions (P >= 20 d) with status, and the searched stars (hosts of every
    scored companion) for the (a, M) conversion."""
    cat = pd.read_csv(CAT)
    sig = cat.set_index('pl_name').sigma_fov_uas.to_dict()
    acc = accel_check.load(res_dir)
    if acc is None:
        print('warning: no accel_check.csv; old acceleration rule (scoring.py)')
    rows = []
    for p in sorted(glob.glob(os.path.join(res_dir, '*', 'summary.json'))):
        rows += scoring.score_system(json.load(open(p)), sig, accel=acc)
    t = pd.DataFrame(rows)
    t = t[t.role == 'sample']
    k = cat[cat.pl_name.isin(t.name)].drop_duplicates('pl_name').set_index('pl_name')
    st = k.assign(plx=k.parallax.fillna(1000/k.dist_pc), star=t.set_index('name').system)
    st = st.drop_duplicates('star').dropna(subset=['plx', 'st_mass', 'sigma_fov_uas'])
    st = st[['star', 'plx', 'st_mass', 'sigma_fov_uas']].reset_index(drop=True)
    t = t[t.P >= PMIN].copy()
    msini = t.mass_type.str.lower().str.replace(' ', '') == 'msini'
    t = t.assign(star=t.system, snr=t.snr, a_au=t.name.map(k.sma_au), m_mj=t.mass_mj/np.where(msini, np.sqrt(3)/2, 1))
    return t.reset_index(drop=True), st


def load_inject(inj_dir):
    acc = accel_check.load_injections(inj_dir)
    if acc is None:
        raise SystemExit(f'run first: python -I validation/accel_check.py --inject {inj_dir}')
    rows = []
    for p in glob.glob(os.path.join(inj_dir, 'real', '*', 'inj*.json')):
        s = json.load(open(p))
        i = s['injection']
        orbit = scoring.score_injection(s)
        mstar = s['star']['st_mass']
        a_au = ((i['P_d']/365.25)**2*(mstar + i['mass_mj']*MJ_MSUN))**(1/3)
        rows.append(dict(star=s['system'], k=i['k'], P=i['P_d'], snr=i['snr'], span=s['span_d'],
                         a_au=a_au, m_mj=i['mass_mj'],
                         status='orbit' if orbit else ('accel' if acc.get((s['system'], i['k'])) else 'missed'),
                         plx=s['star']['parallax_mas'], st_mass=s['star']['st_mass'],
                         sigma_fov_uas=s['star']['sigma_fov_uas']))
    t = pd.DataFrame(rows)
    st = t.drop_duplicates('star')[['star', 'plx', 'st_mass', 'sigma_fov_uas']].dropna().reset_index(drop=True)
    return t, st


def bounds_real(t, st):
    lp, ls = np.log10(t.P.to_numpy()), np.log10(t.snr.to_numpy())
    p10 = 365.25*np.sqrt(A_AU[-1]**3/st.st_mass.to_numpy())
    hi = max(float(np.percentile(lp, 99)), float(np.log10(np.percentile(p10, 75))))
    return (np.log10(PMIN), hi), tuple(float(v) for v in np.percentile(ls, [1, 99]))


# ---------------------------------------------------------------- P-spline fit

def basis(x, lim, nseg):
    t = np.linspace(*lim, nseg + 1)
    h = t[1] - t[0]
    knots = np.r_[t[0] - 3*h, t[0] - 2*h, t[0] - h, t, t[-1] + h, t[-1] + 2*h, t[-1] + 3*h]
    return BSpline.design_matrix(np.clip(x, lim[0], lim[1] - 1e-9), knots, 3).toarray()


def design(lp, ls, g):
    a, b = basis(lp, g['LP'], g['nseg']), basis(ls, g['LS'], g['nseg'])
    return np.einsum('ni,nj->nij', a, b).reshape(len(lp), -1)


def penalty(nseg):
    n = nseg + 3
    d = np.diff(np.eye(n), 2, axis=0)
    D = d.T @ d
    return np.kron(D, np.eye(n)) + np.kron(np.eye(n), D)


def irls(X, y, Pen):
    w = np.zeros(X.shape[1])
    for _ in range(100):
        mu = 1/(1 + np.exp(-(X @ w)))
        W = np.clip(mu*(1 - mu), 1e-9, None)
        step = np.linalg.solve(X.T @ (W[:, None]*X) + Pen, X.T @ (y - mu) - Pen @ w)
        w += step
        if np.max(np.abs(step)) < 1e-8:
            break
    mu = 1/(1 + np.exp(-(X @ w)))
    XWX = X.T @ ((mu*(1 - mu))[:, None]*X)
    edf = float(np.trace(np.linalg.solve(XWX + Pen, XWX)))
    return w, edf


def sigmoid(z):
    return 1/(1 + np.exp(-z))


def fit(t, LP, LS, seed=1):
    """CV choice of (nseg, lam), the fit there, and NBOOT star-bootstrap refits."""
    lp, ls, y = np.log10(t.P.to_numpy()), np.log10(t.snr.to_numpy()), t.det.to_numpy(float)
    rng = np.random.default_rng(seed)
    stars = t.star.unique()
    fold = t.star.map(dict(zip(stars, rng.permutation(len(stars)) % NFOLD))).to_numpy()
    table, best = [], None
    for nseg in NSEG_GRID:
        g = dict(LP=LP, LS=LS, nseg=nseg)
        X, P0 = design(lp, ls, g), penalty(nseg)
        for lam in LAM_GRID:
            loss = 0.0
            for f in range(NFOLD):
                tr = fold != f
                w = irls(X[tr], y[tr], lam*P0)[0]
                mu = np.clip(sigmoid(X[~tr] @ w), 1e-9, 1 - 1e-9)
                loss -= np.sum(y[~tr]*np.log(mu) + (1 - y[~tr])*np.log(1 - mu))
            table.append((nseg, lam, loss/len(t)))
            if best is None or loss < best[2]:
                best = (nseg, lam, loss)
    nseg, lam = best[0], best[1]
    g = dict(LP=LP, LS=LS, nseg=nseg)
    X, Pen = design(lp, ls, g), lam*penalty(nseg)
    w, edf = irls(X, y, Pen)
    groups = [np.flatnonzero(t.star.to_numpy() == s) for s in stars]
    W = np.array([irls(X[i], y[i], Pen)[0] for i in
                  (np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))]) for _ in range(NBOOT))])
    gp, gs = np.linspace(*LP, 120), np.linspace(*LS, 120)
    GP, GS = np.meshgrid(gp, gs, indexing='ij')
    G = design(GP.ravel(), GS.ravel(), g)
    lo, hi = np.percentile(sigmoid(G @ W.T), [16, 84], axis=1)
    return dict(g, lam=lam, edf=edf, w=w, W=W, cv=np.array(table), log10P=gp, log10snr=gs,
                f=sigmoid(G @ w).reshape(GP.shape), f_lo=lo.reshape(GP.shape), f_hi=hi.reshape(GP.shape))


# ---------------------------------------------------------------- (a, M) conversion

def am_map(m, st):
    """Mean completeness over the stars on the (A_AU, M_MJ) grid; fraction of stars for
    which a cell lies beyond the fit's upper period bound."""
    A, M = np.meshgrid(A_AU, M_MJ, indexing='ij')
    mc = M*MJ_MSUN
    tot, cnt = np.zeros(A.shape), np.zeros(A.shape)
    Pmax = 10**m['LP'][1]
    for r in st.itertuples():
        P = 365.25*np.sqrt(A**3/(r.st_mass + mc))
        snr = r.plx*A*mc/(r.st_mass + mc)*1e3/r.sigma_fov_uas
        f = sigmoid(design(np.log10(np.clip(P, PMIN, Pmax)).ravel(), np.log10(snr).ravel(), m) @ m['w']).reshape(A.shape)
        f[P < PMIN] = 0.0
        out = P > Pmax
        tot += np.where(out, 0, f)
        cnt += ~out
    with np.errstate(invalid='ignore'):
        return tot/cnt, 1 - cnt/len(st)


def am_cached(m, st, path):
    ids = np.array(st.star.astype(str), dtype=str)
    if os.path.exists(path):
        c = np.load(path)
        if all(np.array_equal(c[k], v) for k, v in (('w', m['w']), ('stars', ids), ('A_AU', A_AU), ('M_MJ', M_MJ),
                                                     ('LP', np.r_[m['LP']]), ('LS', np.r_[m['LS']]))):
            return c['C'], c['beyond']
    C, beyond = am_map(m, st)
    np.savez(path, C=C, beyond=beyond, A_AU=A_AU, M_MJ=M_MJ, w=m['w'], stars=ids, LP=np.r_[m['LP']], LS=np.r_[m['LS']])
    return C, beyond


# ---------------------------------------------------------------- figure

def contours(ax, x, y, f):
    cs = ax.contour(x, y, f.T, levels=[0.1, 0.5, 0.9], colors='k', linewidths=[1, 2, 1], linestyles=['--', '-', '--'])
    ax.clabel(cs, fmt=lambda v: f'{v:.0%}', fontsize=9)


def scatter_status(ax, x, y, status, count_accel, size=14, alpha=1.0):
    for st_, col, mk, lab in (('missed', ORANGE, 'x', 'missed'), ('orbit', BLUE, 'o', 'orbit'),
                              ('accel', GREEN, 'o', 'acceleration' + ('' if count_accel else ', not counted'))):
        sel = status == st_
        kw = dict(color=col, linewidths=1.0) if mk == 'x' else dict(facecolor=col, edgecolor='white', linewidths=0.4)
        ax.scatter(x[sel], y[sel], s=size, marker=mk, zorder=3, alpha=alpha, label=f'{lab} ({int(sel.sum())})', **kw)


def figure(kind, t, st, maps, ams, out):
    fig, axes = plt.subplots(2, 2, figsize=(16, 13), gridspec_kw=dict(hspace=0.42, wspace=0.18))
    real = kind == 'real'
    mk = (14, 1.0) if real else (3, 0.5)          # marker size, opacity: 6120 injections need small points
    for j, (col, count_accel, title) in enumerate(COLS):
        m, (C, beyond) = maps[col], ams[col]
        ax = axes[0, j]
        pc = ax.pcolormesh(10**m['log10P'], 10**m['log10snr'], m['f'].T, cmap='Blues', vmin=0, vmax=1,
                           shading='auto', gid='guide')
        contours(ax, 10**m['log10P'], 10**m['log10snr'], m['f'])
        ax.axvline(np.median(t.span), color='0.3', ls=':', lw=1.2, gid='guide')
        S = 10**np.r_[m['LS']]
        scatter_status(ax, t.P.to_numpy(), np.clip(t.snr.to_numpy(), *S), t.status.to_numpy(), count_accel, *mk)
        ax.set(xscale='log', yscale='log', xlim=10**np.r_[m['LP']], ylim=10**np.r_[m['LS']],
               xlabel='published period (d)' if real else 'injected period (d)',
               ylabel='median forecast S/N' if real else 'injected S/N')
        ax.set_title(f'{title}\n{m["nseg"]} segments/axis, edf {m["edf"]:.1f} (CV); dotted: median DR4 span',
                     fontsize=12)
        ax = axes[1, j]
        Cm = np.where(beyond > 0.5, np.nan, C)
        ax.pcolormesh(A_AU, M_MJ, Cm.T, cmap='Blues', vmin=0, vmax=1, shading='auto', gid='guide')
        contours(ax, A_AU, M_MJ, Cm)
        scatter_status(ax, t.a_au.to_numpy(), t.m_mj.to_numpy(), t.status.to_numpy(), count_accel, *mk)
        ## one legend per column, below its bottom panel: never covers data or titles
        leg = ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=3, fontsize=10,
                        markerscale=1.5 if real else 3, **LEG)
        for h in leg.legend_handles:
            h.set_alpha(1)
        ax.set(xscale='log', yscale='log', xlim=A_AU[[0, -1]], ylim=M_MJ[[0, -1]], xlabel='semi-major axis (AU)',
               ylabel=(r'$M\sin i\,/\,0.866$' if real else 'true mass') + r' ($M_\mathrm{J}$)')
        ax.set_title(f'{title}: mean over {len(st)} stars\nblank: P > {10**m["LP"][1]:.0f} d (beyond the fit) '
                     'for most stars', fontsize=12)
    cb = fig.colorbar(pc, ax=axes.ravel().tolist(), pad=0.02, fraction=0.03)
    cb.ax.set_title('completeness', fontsize=11)
    n = t.status.value_counts()
    head = (f'Known companions of the real DR4 search: {len(t)} (P >= {PMIN:g} d) around {t.star.nunique()} stars'
            if real else f'Injections into the real DR4 epochs: {len(t)} around {t.star.nunique()} stars (9 per star, 3x3 grid)')
    fig.suptitle(f'{head}; {n.get("orbit", 0)} orbits, {n.get("accel", 0)} accelerations, {n.get("missed", 0)} missed\n'
                 'detected = orbit (P within 25%, a* within 10x) [+ acceleration consistent with the companion]',
                 fontsize=13)
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--real', metavar='RESULTS_DIR')
    g.add_argument('--inject', metavar='INJ_DIR')
    a = ap.parse_args()
    kind = 'real' if a.real else 'inject'
    t, st = load_real(a.real) if a.real else load_inject(a.inject)
    LP, LS = bounds_real(t, st) if a.real else (INJ_LP, INJ_LS)
    maps, ams, save = {}, {}, {}
    for col, count_accel, _ in COLS:
        d = t.assign(det=(t.status == 'orbit') | (count_accel & (t.status == 'accel')))
        m = fit(d, LP, LS)
        maps[col] = m
        ams[col] = am_cached(m, st, os.path.join(FIG, f'completeness_{kind}_am_{col}.npz'))
        save.update({f'{col}_{k}': np.asarray(v) for k, v in m.items()})
        save.update({f'{col}_am': ams[col][0], f'{col}_am_beyond': ams[col][1]})
        print(f'{col}: P {10**LP[0]:.0f}-{10**LP[1]:.0f} d, S/N {10**LS[0]:.3g}-{10**LS[1]:.3g}; '
              f'CV {m["nseg"]} segments, lambda {m["lam"]:g}, edf {m["edf"]:.1f}', flush=True)
    out = os.path.join(FIG, f'completeness_{kind}')
    np.savez(out + '.npz', A_AU=A_AU, M_MJ=M_MJ, **save)
    figure(kind, t, st, maps, ams, out + '.png')
    print(t.status.value_counts().to_dict())
    print(out + '.png')


if __name__ == '__main__':
    main()
