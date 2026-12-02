"""Day-1 task (Judah, 2026-12-01): blind search of the real Gaia DR4 epoch astrometry of
the stage-2 fit-set systems, scored against the published orbits (no RV comparison).

Per system: load its DR4 epochs (`data.load_gaia_dr4`), run `search.run_search` with
the [search] settings of configs/search.toml (scan-pair jitter prior, trend
terms), and match each detection to the system's published companions by period
(|P/P_pub - 1| < match_tol, nearest first, largest median forecast SNR first).
Companions:
  sample     stage-1 catalog companion of a fit-set system: scored
  resonant   resonance-flagged (sample/catalog.py): matchable, not scored (Judah, 2026-12-01)
  context    known companion that failed a census cut (sample/census_cut_companions.csv,
             e.g. SMA > 5 AU): matchable, not scored
A detection that matches none is listed as unmatched ('spurious' in the summary).

DR4 input: one archive-format epoch file per system, <DR4_DIR>/<source_id>.csv (the
format of data_conversion/GaiaDR4_data_<X>.csv). The release DataLink product
(RETRIEVAL_TYPE=EPOCH_ASTROMETRY, DATA_STRUCTURE=DATAMODEL_GAIA) has the
pre-release columns (2026-12-02); convert it with
data_conversion/data_converter.gaia_data_converter(sid, outfile, infile=...).

Outputs (<OUT>/<name>/, not in git): summary.json (read by validation/recovery_plot.py:
companions with role, P_ref = published period, found), <name>.log; step arrays
(save_dir) and step figures only with --figures. One line per system is appended to
<OUT>/index.csv.

Usage:
  python -I validation/dr4_search.py --dr4-dir DIR --out OUT [--systems A B ...]
                                     [--task I --ntasks N] [--figures] [--cpus C]
                                     [--M M] [--max-companions K]   (smoke tests)
    default systems: every fit-set system (sample/stage1_systems.csv, fit_set);
    --task/--ntasks: this Slurm array task's share (systems I, I+N, I+2N, ...);
    done systems (summary.json present) are skipped, so a rerun resumes.
  python -I validation/dr4_search.py --test
    Gaia-4 pre-release epochs, M = 10, max_companions = 1, into a scratch folder.
"""
import argparse
import datetime
import json
import os
import sys
import time

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')

import numpy as np    # noqa: E402
import pandas as pd   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for d in ('blind_search', 'validation', 'sample'):
    sys.path.insert(0, os.path.join(ROOT, d))
import common      # noqa: E402
import census      # noqa: E402

CATALOG = os.path.join(ROOT, 'sample', 'stage1_catalog.csv')
CUT = os.path.join(ROOT, 'sample', 'census_cut_companions.csv')
NAMES = os.path.join(ROOT, 'sample', 'system_names.csv')
TEST_FILE = os.path.join(ROOT, 'data_conversion', 'GaiaDR4_data_Gaia4.csv')


def systems_table():
    """One row per fit-set system: source_id (str), display name."""
    cat = pd.read_csv(CATALOG, dtype={'system_id': str}, low_memory=False)
    sid = sorted(cat.loc[cat.fit_set, 'system_id'].unique())
    names = pd.read_csv(NAMES, dtype=str)
    key = [c for c in names.columns if 'id' in c.lower()][0]
    col = [c for c in names.columns if c != key][0]
    nm = dict(zip(names[key], names[col]))
    return pd.DataFrame(dict(source_id=sid, name=[nm.get(s, s) for s in sid]))


def published(source_id):
    """The system's published companions: name, role, P, median forecast SNR."""
    cat = pd.read_csv(CATALOG, dtype={'system_id': str}, low_memory=False)
    c = cat[cat.system_id == source_id]
    rows = [dict(name=r.pl_name, role='resonant' if r.resonance_member else 'sample', P_pub_d=float(r.period_d),
                 snr_med=float(s), mass_mj=float(r.mass_mj), mass_type=r.mass_type, e_pub=r.pl_orbeccen,
                 ref=r.pl_refname) for r, s in zip(c.itertuples(), census.median_snr(c))]
    if os.path.exists(CUT):
        k = pd.read_csv(CUT, dtype={'source_id': str}, low_memory=False)
        k = k[(k.source_id.str.split('.').str[0] == source_id) & k.period_d.notna()]
        rows += [dict(name=r.pl_name, role='context', P_pub_d=float(r.period_d), snr_med=np.nan,
                      mass_mj=r.mass_mj, mass_type=r.mass_type, e_pub=r.pl_orbeccen, ref=r.pl_refname,
                      cut_reason=r.cut_reason) for r in k.itertuples()]
    return rows


def match(found, comps, tol):
    """Pair published companions with detections (nearest period, within tol);
    scored companions first, in order of median forecast SNR."""
    left, rows = list(range(len(found))), []
    order = sorted(comps, key=lambda c: (c['role'] != 'sample', -np.nan_to_num(c['snr_med'], nan=-1)))
    for c in order:
        cand = [i for i in left if abs(found[i]['P_d']/c['P_pub_d'] - 1) < tol]
        i = min(cand, key=lambda i: abs(found[i]['P_d']/c['P_pub_d'] - 1)) if cand else None
        if i is not None:
            left.remove(i)
        rows.append(dict(c, P_ref=c['P_pub_d'], found=found[i] if i is not None else None))
    return rows, [found[i] for i in left]


def epoch_file(dr4_dir, source_id):
    return os.path.join(dr4_dir, f'{source_id}.csv')


def search_one(source_id, name, path, out_root, s, figures=False, executor=None):
    import data
    import model
    import search
    out = os.path.join(out_root, name)
    os.makedirs(out, exist_ok=True)
    comps = published(source_id)
    stack = model.Stack([data.load_gaia_dr4(path, seed=int(source_id) % 2**32)])
    t0 = time.time()
    res = search.run_search(stack, executor=executor, M=s['M'], fap=s['fap'], pmin=s['pmin_d'],
                            max_companions=s['max_companions'], truth=[c['P_pub_d'] for c in comps],
                            tol=s['match_tol'], label=name, out_dir=out if figures else None,
                            save_dir=out if figures else None, truth_label='published period',
                            e_max=s.get('e_max'), max_trend=s.get('max_trend', 0),
                            jitter_prior=common.JITTER_PRIOR[s['jitter_prior']])
    found = common.found_orbits(res['stack'], res['known'])
    rows, spurious = match(found, comps, s['match_tol'])
    steps = [{k: v for k, v in st.items() if k not in ('dbic', 'maxima', 'known_before', 'known_after')}
             for st in res['steps']]
    summ = dict(dataset=name, system=name, source_id=source_id, data=path, settings=s,
                code_version=common.code_version(), date=datetime.date.today().isoformat(),
                minutes=(time.time() - t0)/60, n_transits=int(stack.n), span_d=float(stack.span),
                steps=steps, found=found, companions=rows, spurious=spurious,
                trend=res['trend'], trend_log=res['trend_log'])
    json.dump(summ, open(os.path.join(out, 'summary.json'), 'w'), indent=1, default=float)
    return summ


def line(summ):
    sc = [c for c in summ['companions'] if c['role'] == 'sample']
    return dict(system=summ['system'], source_id=summ['source_id'], n_transits=summ['n_transits'],
                n_found=len(summ['found']), n_sample=len(sc), n_sample_found=sum(c['found'] is not None for c in sc),
                n_spurious=len(summ['spurious']), trend=summ['trend'], minutes=round(summ['minutes'], 2))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dr4-dir'), ap.add_argument('--out')
    ap.add_argument('--systems', nargs='*', help='display names or source_ids (default: the fit set)')
    ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
    ap.add_argument('--ntasks', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_COUNT', 1)))
    ap.add_argument('--cpus', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', 0)) or None)
    ap.add_argument('--figures', action='store_true')
    ap.add_argument('--M', type=int, help='override M (smoke tests)')
    ap.add_argument('--max-companions', type=int, help='override max_companions (smoke tests)')
    ap.add_argument('--test', action='store_true')
    a = ap.parse_args()
    s = common.search_config()
    s.update({k: v for k, v in (('M', a.M), ('max_companions', a.max_companions)) if v})
    tab = systems_table()
    if a.test:
        s.update(M=10, max_companions=1)
        sid = '1457486023639239296'                       # Gaia-4 (display name PMJ135803141)
        out = a.out or os.path.join(HERE, 'results', 'dr4_search_test')
        summ = search_one(sid, 'Gaia4_test', TEST_FILE, out, s, figures=a.figures)
        for c in summ['companions']:
            f = c['found']
            print(f"  {c['name']} ({c['role']}): P_pub {c['P_pub_d']:.1f} d -> "
                  + (f"found P {f['P_d']:.1f} d, a_star {f['a_star_mas']:.3g} mas" if f else 'not found'))
        print('spurious:', [round(f['P_d'], 1) for f in summ['spurious']], '| wrote', out)
        return
    if not (a.dr4_dir and a.out):
        ap.error('--dr4-dir and --out are required (or --test)')
    if a.systems:
        want = {x.replace('-', '').replace(' ', '') for x in a.systems}
        tab = tab[tab.name.str.replace('-', '').str.replace(' ', '').isin(want) | tab.source_id.isin(want)]
    tab = tab.iloc[a.task::a.ntasks]
    os.makedirs(a.out, exist_ok=True)
    from concurrent.futures import ProcessPoolExecutor
    ncpu = a.cpus or max(1, (os.cpu_count() or 2) - 1)
    print(f'task {a.task}/{a.ntasks}: {len(tab)} systems, {ncpu} worker processes', flush=True)
    with ProcessPoolExecutor(ncpu) as ex:
        for r in tab.itertuples():
            if os.path.exists(os.path.join(a.out, r.name, 'summary.json')):
                continue
            path = epoch_file(a.dr4_dir, r.source_id)
            if not os.path.exists(path):
                print(f'{r.name}: no DR4 epoch file ({path})', flush=True)
                continue
            try:
                summ = search_one(r.source_id, r.name, path, a.out, s, figures=a.figures, executor=ex)
                row = line(summ)
                print(row, flush=True)
            except Exception as err:                       # log and go on with the next system
                row = dict(system=r.name, source_id=r.source_id, error=repr(err))
                print(row, flush=True)
            pd.DataFrame([row]).to_csv(os.path.join(a.out, 'index.csv'), mode='a', index=False,
                                       header=not os.path.exists(os.path.join(a.out, 'index.csv')))


if __name__ == '__main__':
    main()
