"""Gaia DR4 NSS orbits of the fit-set hosts, from the local all-sky NSS mirror.

Reads nss_two_body_orbit, nss_multiple_orbits and their _supp tables (VOParquet, verified
snapshot nss_catalogues_verified_20261202T141618Z) and keeps every row whose source_id is a
fit-set host (targets/fitset_flathub.csv, plus the two hosts recovered through non-probable
DR4 neighbours). Multiple-orbit rows are flattened into one row per orbit. No solution is
selected here: validation/param_comparison_plot.py matches orbits to companions.

Needs pyarrow (/work/bowler/jxuan/gaiadr4/.venv/bin/python, as USE_DATA.md says).

Usage: python -I nss_fitset.py /path/to/dr4_sensitivity /path/to/dr4_epoch_astrometry
Writes <dr4_sensitivity>/validation/results/nss_fitset.csv.
"""
import sys
from pathlib import Path

import pandas as pd
import pyarrow.dataset as ds

NSS = Path('/nodes/siriusb/work/bowler/gaia_dr4/releases/dr4/flathub_globus/staging/'
           'nss_catalogues_20261202T133824Z/raw/Non-single_stars')
TABLES = ['NssTwoBodyOrbit', 'NssTwoBodyOrbitSupp', 'NssMultipleOrbits', 'NssMultipleOrbitsSupp']
EXTRA_IDS = {1997273733838973568: 'HD220842', 6369544118967219968: 'HD196067'}   # non-probable neighbours
ORBIT = ['period', 'eccentricity', 'inclination', 'arg_periastron', 'pos_ascending_node', 'semi_major_axis',
         'a_thiele_innes', 'b_thiele_innes', 'f_thiele_innes', 'g_thiele_innes', 'semi_amplitude_primary']
KEEP = ['source_id', 'solution_id', 'solution_type', 'significance', 'parallax', 'parallax_error']


def main(repo, root):
    ids = pd.read_csv(root / 'targets' / 'fitset_flathub.csv', dtype={'dr3_source_id': 'int64'})
    ids = ids.dropna(subset=['dr4_source_id']).astype({'dr4_source_id': 'int64'})
    name = dict(zip(ids.dr4_source_id, ids.name)) | EXTRA_IDS
    dr3 = dict(zip(ids.dr4_source_id, ids.dr3_source_id))
    out = []
    for t in TABLES:
        tab = ds.dataset(NSS / t / 'data', format='parquet', partitioning='hive')
        df = tab.to_table(filter=ds.field('source_id').isin(list(name))).to_pandas()
        orbits = [(1, ORBIT)] + ([(2, [c + '2' for c in ORBIT])] if 'period2' in df else [])
        for k, cols in orbits:
            have = [c for c in cols if c in df]
            o = df[KEEP + have].rename(columns={c: c.rstrip('2') for c in have})
            o = o[o.period.notna()].assign(table=t, orbit=k)
            out.append(o)
        print(f'{t}: {len(df)} rows, {df.source_id.nunique()} hosts')
    res = pd.concat(out, ignore_index=True)
    res.insert(0, 'system', res.source_id.map(name))
    res.insert(2, 'dr3_source_id', res.source_id.map(dr3).astype('Int64'))
    path = repo / 'validation' / 'results' / 'nss_fitset.csv'
    res.to_csv(path, index=False)
    print(f'{len(res)} orbits of {res.source_id.nunique()} hosts -> {path}')


if __name__ == '__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]))
