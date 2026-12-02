"""Synthetic Gaia DR4 datasets of every census host with a plausibly recoverable companion,
with the truth built from the census orbits (Judah, 2026-12-02).

The benchmark generator (synthetic_dr4.py) starts from a reference RV fit, which needs the
system's RV tables; those exist for only a few census hosts. This "census" set instead takes
each companion's published orbit from sample/census_table.csv, so it covers every
recoverable host (185 on 2026-12-02). Everything after the truth (gaiamock epochs, noise,
CSV layout, seeds) is synthetic_dr4.py's, unchanged.

Truth of one dataset (`draw_census_truth`):
  companions  every census companion of the host (role 'target', recoverable or not), and
              every companion of the host cut from the census with a period
              (sample/census_cut_companions.csv, role 'context': injected and matchable,
              not scored, as in the benchmarks)
  P, e, omega published; e unreported -> 0; omega unreported -> uniform random
  phase       from the published Tp (BJD; TDB taken as TCB, a < 1 min difference);
              no Tp -> uniform random mean anomaly
  K           published; unreported -> from the published mass, P, e and host mass at sin i = 1
  i, Omega    random: cos i uniform in [-1, 1], Omega uniform in [0, 360) deg
  mass        'M sin i' companions: the mass that gives K at the drawn i (as synthetic_dr4);
              'true mass' companions: the published mass (the drawn i only orients the orbit)
  host        Gaia DR3 position, parallax, proper motion, G (synthetic/data/gaia_dr3_astrometry.csv,
              filled for all hosts at once by `prefetch_hosts`); mass from the census
Not modelled: RV trends and their companions (no RV fit here), so the search's trend terms
are tested only by the context companions. Every drawn or derived value is recorded in the
truth file ('filled').

Outputs: synthetic/benchmarks/census/<name>_seed<k>.csv, _noplanet.csv, _truth.json
(gitignored, like the benchmarks); <name> = sample/system_names.csv display name, as in the
real-DR4 runs. Existing datasets are never overwritten.

Sets: 'census' (above) and 'fitset': the fit-set systems with a real DR4 epoch file in
$DR4_DIR (2026-12-02: the 357 converted from jxuan's FlatHUB download), the synthetic twin
of the real DR4 run. Same truths and datasets for hosts in both.

Run:   python -I synthetic/benchmark.py --set census generate      (all datasets)
       python -I synthetic/census_synthetic.py --set fitset --prefetch
       python -I synthetic/census_synthetic.py --prefetch          (host astrometry cache only)
       python -I synthetic/census_synthetic.py --system HD17155 --seed 1
Test:  python -I synthetic/census_synthetic.py --test
"""
import argparse
import io
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import synthetic_dr4 as sd   # noqa: E402  (also sets up the blind_search / injection paths)
import injection             # noqa: E402
import orbit                 # noqa: E402

CENSUS = os.path.join(ROOT, 'sample', 'census_table.csv')
CUT = os.path.join(ROOT, 'sample', 'census_cut_companions.csv')
NAMES = os.path.join(ROOT, 'sample', 'system_names.csv')
OUT_DIR = os.path.join(HERE, 'benchmarks', 'census')      # gitignored (synthetic/benchmarks/*)
SEEDS = [1, 2, 3, 4, 5]
TREF_MJD = sd.J2016_MJD


# ---- inputs --------------------------------------------------------------------------

def _census():
    return pd.read_csv(CENSUS, dtype={'source_id': str}, low_memory=False)


CATALOG = os.path.join(ROOT, 'sample', 'stage1_catalog.csv')


def fitset_ids(dr4_dir=None):
    """DR3 source_ids of the 'fitset' set: the fit-set systems (sample/stage1_catalog.csv)
    that have a real DR4 epoch file <DR4_DIR>/<source_id>.csv, so the synthetic run covers
    exactly the systems of the real DR4 run (Judah, 2026-12-02). DR4_DIR: argument, else
    the environment (slurm/env.sh)."""
    d = dr4_dir or os.environ.get('DR4_DIR')
    if not d:
        raise RuntimeError("set DR4_DIR (slurm/env.sh) for the 'fitset' set")
    cat = pd.read_csv(CATALOG, dtype={'system_id': str}, usecols=['system_id', 'fit_set'])
    ids = sorted(cat.loc[cat.fit_set, 'system_id'].unique())
    return {s for s in ids if os.path.exists(os.path.join(d, f'{s}.csv'))}


def systems(seeds=SEEDS, which='census'):
    """The census set ('census': one entry per host with a recoverable companion) or the
    'fitset' set (fitset_ids), in the benchmarks.toml layout (name, label, seeds) plus
    source_id. Both draw their truths from the census orbits, so a host in both sets has
    the same datasets (same name and seed), kept once in OUT_DIR."""
    c = _census()
    if which == 'census':
        hosts = c[c.recoverable == True].drop_duplicates('source_id')   # noqa: E712
    elif which == 'fitset':
        hosts = c[c.source_id.isin(fitset_ids())].drop_duplicates('source_id')
    else:
        raise ValueError(f'unknown set {which!r}')
    names = pd.read_csv(NAMES, dtype=str).set_index('system_id').display_name
    out = [dict(name=names[r.source_id], label=r.hostname, source_id=r.source_id, seeds=list(seeds))
           for r in hosts.itertuples()]
    assert len({s['name'] for s in out}) == len(out), 'duplicate system names'
    return sorted(out, key=lambda s: s['name'])


def companions_of(source_id):
    """Census rows (role 'target') and cut rows with a period (role 'context') of one host."""
    c = _census()
    rows = [dict(r._asdict(), role='target') for r in c[c.source_id == source_id].itertuples()]
    k = pd.read_csv(CUT, dtype={'source_id': str}, low_memory=False)
    k = k[(k.source_id.str.split('.').str[0] == source_id) & k.period_d.notna()]
    rows += [dict(r._asdict(), role='context') for r in k.itertuples()]
    return rows


def prefetch_hosts(source_ids):
    """Fill synthetic_dr4's Gaia DR3 cache for every host in one archive query (logged in
    with GAIA_USER / GAIA_PASSWORD when set: the anonymous queue is often full), so array
    tasks never write the cache concurrently. Returns the number fetched."""
    have = set(pd.read_csv(sd.GAIA_CACHE).source_id.astype(str)) if os.path.exists(sd.GAIA_CACHE) else set()
    need = sorted(set(map(str, source_ids)) - have)
    if not need:
        return 0
    import requests
    base = 'https://gea.esac.esa.int/tap-server'
    s = requests.Session()
    if os.environ.get('GAIA_USER') and os.environ.get('GAIA_PASSWORD'):
        r = s.post(base + '/login', data=dict(username=os.environ['GAIA_USER'],
                                              password=os.environ['GAIA_PASSWORD']), timeout=60)
        r.raise_for_status()
    try:
        q = ('SELECT source_id, ra, dec, parallax, pmra, pmdec, ref_epoch, phot_g_mean_mag '
             f"FROM gaiadr3.gaia_source WHERE source_id IN ({', '.join(need)})")
        r = s.post(base + '/tap/sync', timeout=300,
                   data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q))
        if r.status_code != 200 or r.text.lstrip().startswith('<'):
            raise RuntimeError(f'Gaia archive: HTTP {r.status_code}: {r.text[:300]}')
        new = pd.read_csv(io.StringIO(r.text))
    finally:
        try:
            s.post(base + '/logout', timeout=30)
        except Exception:
            pass
    missing = set(need) - set(new.source_id.astype(str))
    if missing:
        raise RuntimeError(f'not in gaiadr3.gaia_source: {sorted(missing)}')
    os.makedirs(os.path.dirname(sd.GAIA_CACHE), exist_ok=True)
    old = pd.read_csv(sd.GAIA_CACHE) if os.path.exists(sd.GAIA_CACHE) else None
    pd.concat([old, new]).to_csv(sd.GAIA_CACHE, index=False)
    return len(new)


def host_astrometry(source_id):
    """synthetic_dr4's cached DR3 astrometry; never queries (run --prefetch first)."""
    c = pd.read_csv(sd.GAIA_CACHE, dtype={'source_id': str})
    r = c[c.source_id == str(source_id)]
    if r.empty:
        raise KeyError(f'{source_id} not in {sd.GAIA_CACHE}: run census_synthetic.py --prefetch')
    return r.iloc[0].to_dict()


# ---- ground truth --------------------------------------------------------------------

def _num(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def draw_census_truth(rows, host, mstar, rng):
    comps = []
    for r in rows:
        P = float(r['period_d'])
        filled = {}
        e = _num(r.get('pl_orbeccen'))
        if e is None:
            e, filled['e'] = 0.0, 'unreported: 0'
        om_deg = _num(r.get('omega_deg'))
        if om_deg is None:
            om_deg, filled['omega'] = math.degrees(rng.uniform(0, 2*np.pi)), 'unreported: random'
        tp = _num(r.get('Tp_bjd_tdb'))
        if tp is None:
            M0 = rng.uniform(0, 2*np.pi)
            filled['phase'] = 'no Tp: random mean anomaly'
            tp = (TREF_MJD - M0/(2*np.pi)*P) + sd.BJD_MJD
        else:
            M0 = (2*np.pi*(TREF_MJD - (tp - sd.BJD_MJD))/P) % (2*np.pi)
        mass_pub = float(r['mass_mj'])
        true_mass = str(r.get('mass_type', '')).strip().lower() == 'true mass'
        inc = math.acos(rng.uniform(-1, 1))
        Omega = rng.uniform(0, 2*np.pi)
        K = _num(r.get('K_ms'))
        if true_mass:
            m = mass_pub
            if K is None:
                K, filled['K'] = injection.k_from_mass(P, e, inc, m, mstar), 'from the true mass at the drawn i'
            msini = m*abs(math.sin(inc))
        else:
            if K is None:
                K = injection.k_from_mass(P, e, np.pi/2, mass_pub, mstar)
                filled['K'] = 'from M sin i, P, e and the host mass'
            m = sd.true_mass_mj(P, e, K, inc, mstar)
            msini = sd.true_mass_mj(P, e, K, np.pi/2, mstar)
        m_sun = m*injection.GM_JUP/injection.GM_SUN
        a_au = ((mstar + m_sun)*(P/365.25)**2)**(1/3)
        a_star = a_au*host['parallax']*m_sun/(mstar + m_sun)
        om = math.radians(om_deg)
        c = dict(name=r['pl_name'], role=r['role'],
                 rv_based=dict(P_d=P, K_ms=K, e=e, omega_star_deg=om_deg, M0_deg=math.degrees(M0),
                               Tp_bjd_tcb=tp),
                 random=dict(inc_deg=math.degrees(inc), Omega_deg=math.degrees(Omega)),
                 derived=dict(mass_mj=m, msini_mj=msini, a_au=a_au, a_star_mas=a_star,
                              thiele_innes_ABFG_mas=list(orbit.ti_from_elements(a_star, inc, om, Omega))),
                 tref_mjd=TREF_MJD,
                 census=dict(mass_mj=mass_pub, mass_type=r.get('mass_type'), recoverable=r.get('recoverable'),
                             snr=_num(r.get('snr')), ref=r.get('pl_refname')),
                 filled=filled)
        if r['role'] == 'context':
            c['cut_reason'] = r.get('cut_reason')
        comps.append(c)
    return dict(companions=comps, rv_trend_coefs=[],
                fixed=dict(mstar_msun=mstar, ra_deg=host['ra'], dec_deg=host['dec'],
                           parallax_mas=host['parallax'], pmra_masyr=host['pmra'],
                           pmdec_masyr=host['pmdec'], G=host['phot_g_mean_mag'],
                           ref_epoch_mjd=sd.J2016_MJD))


def make_census_system(name, seed, force=False, which='census'):
    sysd = next(s for s in systems(which=which) if s['name'] == name)
    stem = os.path.join(OUT_DIR, f'{name}_seed{seed}')
    if os.path.exists(f'{stem}_truth.json') and not force:
        raise FileExistsError(f'{stem}_truth.json exists: datasets are frozen (force=True to replace)')
    rng = sd.rng_for(name, seed)
    rows = companions_of(sysd['source_id'])
    mstar = float(rows[0]['st_mass'])
    host = host_astrometry(sysd['source_id'])
    ## A DR3 2-parameter solution (very bright stars, e.g. nu Oct A, G = 3.5) has no parallax
    ## or proper motion: the parallax then comes from the census distance (as the census's
    ## own S/N does) and the proper motion is 0 (the search fits it, so its value does not
    ## matter). Recorded in the truth's 'host_filled' (2026-12-02).
    host_filled = {}
    if not np.isfinite(float(host['parallax'])):
        host['parallax'] = 1000/float(rows[0]['dist_pc'])
        host_filled['parallax'] = f"no DR3 parallax: 1000/census dist_pc ({rows[0]['dist_source']})"
    for k in ('pmra', 'pmdec'):
        if not np.isfinite(float(host[k])):
            host[k] = 0.0
            host_filled[k] = 'no DR3 proper motion: 0 (fitted by the search)'
    truth = draw_census_truth(rows, host, mstar, rng)
    ast = sd.make_astrometry(truth, rng)
    os.makedirs(OUT_DIR, exist_ok=True)
    sd.write_csv(f'{stem}.csv', ast['t'], ast['psi'], ast['fal'], ast['row'], ast['planets'], ast['sig'])
    sd.write_csv(f'{stem}_noplanet.csv', ast['t'], ast['psi'], ast['fal'], ast['row'], ast['noplanet'], ast['sig'])
    truth.update(system=name, label=sysd['label'], source_id=sysd['source_id'], seed=seed, noise=ast['noise'],
                 truth_source='census orbits (synthetic/census_synthetic.py); no RV fit, no trend companion',
                 host_filled=host_filled)
    json.dump(truth, open(f'{stem}_truth.json', 'w'), indent=1, default=float)
    print(f'wrote {stem}.csv, _noplanet.csv, _truth.json', flush=True)
    return truth


# ---- test ----------------------------------------------------------------------------

def selftest():
    s = systems()
    assert len(s) >= 180, len(s)
    # a true-mass companion keeps its mass; an M sin i companion's mass >= M sin i
    rng = np.random.default_rng(1)
    host = dict(ra=10.0, dec=20.0, parallax=50.0, pmra=0.0, pmdec=0.0, phot_g_mean_mag=8.0)
    base = dict(pl_name='x', role='target', period_d=1000.0, pl_orbeccen=0.3, omega_deg=40.0,
                Tp_bjd_tdb=2455000.0, mass_mj=5.0, K_ms=float('nan'), recoverable=True, snr=3.0)
    t = draw_census_truth([dict(base, mass_type='true mass')], host, 1.0, rng)['companions'][0]
    assert abs(t['derived']['mass_mj'] - 5.0) < 1e-12 and 'K' in t['filled']
    t = draw_census_truth([dict(base, mass_type='M sin i')], host, 1.0, rng)['companions'][0]
    assert t['derived']['mass_mj'] >= 5.0 - 1e-6 and abs(t['derived']['msini_mj'] - 5.0) < 1e-6
    # Tp -> M0: the companion is at periastron at Tp
    tp_mjd = t['rv_based']['Tp_bjd_tcb'] - sd.BJD_MJD
    M = orbit.mean_anomaly(tp_mjd, 1000.0, math.radians(t['rv_based']['M0_deg']), t['tref_mjd'])
    assert abs(((M + np.pi) % (2*np.pi)) - np.pi) < 1e-9
    # missing e, omega, Tp are filled and recorded
    t = draw_census_truth([dict(base, mass_type='M sin i', pl_orbeccen=None, omega_deg=None, Tp_bjd_tdb=None,
                                K_ms=50.0)], host, 1.0, rng)['companions'][0]
    assert set(t['filled']) == {'e', 'omega', 'phase'} and t['rv_based']['e'] == 0.0
    print(f'census_synthetic.py test passed ({len(s)} census systems)')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--system')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--prefetch', action='store_true')
    ap.add_argument('--set', default='census', choices=['census', 'fitset'])
    ap.add_argument('--test', action='store_true')
    a = ap.parse_args()
    if a.test:
        selftest()
    elif a.prefetch:
        print(f'fetched {prefetch_hosts([s["source_id"] for s in systems(which=a.set)])} hosts into {sd.GAIA_CACHE}')
    elif a.system:
        make_census_system(a.system, a.seed, which=a.set)
    else:
        print(__doc__)
