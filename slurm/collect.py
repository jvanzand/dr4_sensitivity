"""After a Slurm array run (slurm/search.sbatch): count what finished, list what to
rerun, and draw the recovery plot.

  dr4        expected = the fit-set systems (or --systems); done = <OUT>/<name>/summary.json;
             failed = error rows in <OUT>/index.csv; no data = no epoch file in --dr4-dir
  synthetic  expected = the benchmark datasets of synthetic/benchmarks.toml (or --system);
             done = <OUT>/<stem>/summary.json; also prints synthetic/benchmark.py's compare table

Writes <OUT>/collect_report.txt, <OUT>/rerun.txt (one system or dataset per line; empty
if nothing to rerun) and <OUT>/recovery_forecast_snr.png (validation/recovery_plot.py).

Usage: python -I slurm/collect.py --mode dr4|synthetic --out OUT [--dr4-dir DIR]
                                  [--systems A B ...] [--system NAME]
Test mode: slurm/local_test.sh runs it on the outputs of a local array run.
"""
import argparse
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for d in ('validation', 'synthetic', 'blind_search', 'sample'):
    sys.path.insert(0, os.path.join(ROOT, d))


def collect_dr4(out, dr4_dir, systems):
    import dr4_search
    tab = dr4_search.systems_table()
    if systems:
        want = {x.replace('-', '').replace(' ', '') for x in systems}
        tab = tab[tab.name.isin(want) | tab.source_id.isin(want)]
    idx = pd.read_csv(os.path.join(out, 'index.csv'), dtype=str) if os.path.exists(os.path.join(out, 'index.csv')) else None
    failed = set(idx.system[idx['error'].notna()]) if idx is not None and 'error' in idx else set()
    rows = []
    for r in tab.itertuples():
        done = os.path.exists(os.path.join(out, r.name, 'summary.json'))
        has = dr4_dir is None or os.path.exists(dr4_search.epoch_file(dr4_dir, r.source_id))
        rows.append(dict(name=r.name, status='done' if done else 'no DR4 file' if not has
                         else 'failed' if r.name in failed else 'not run'))
    return pd.DataFrame(rows)


def collect_synthetic(out, system, dataset_set='benchmarks'):
    import benchmark
    benchmark.use_set(dataset_set)
    benchmark.RESULTS = out
    rows = [dict(name=stem, status='done' if os.path.exists(os.path.join(out, stem, 'summary.json')) else 'not run')
            for _, _, _, stem in benchmark.datasets(benchmark.config(), system)]
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['dr4', 'synthetic'], required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--dr4-dir')
    ap.add_argument('--systems', nargs='*')
    ap.add_argument('--system')
    ap.add_argument('--set', default='benchmarks', choices=['benchmarks', 'census', 'fitset'],
                    help='synthetic dataset set (benchmark.py --set)')
    a = ap.parse_args()
    t = (collect_dr4(a.out, a.dr4_dir, a.systems) if a.mode == 'dr4'
         else collect_synthetic(a.out, a.system, a.set))
    counts = t.status.value_counts().to_dict()
    lines = [f'{a.mode} run in {a.out}: {len(t)} expected; ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items()))]
    for st in ('failed', 'not run', 'no DR4 file'):
        names = t.name[t.status == st].tolist()
        if names:
            lines.append(f'{st} ({len(names)}): ' + ' '.join(names))
    rerun = t.name[t.status.isin(['failed', 'not run'])].tolist()
    open(os.path.join(a.out, 'rerun.txt'), 'w').write(''.join(n + '\n' for n in rerun))
    if (t.status == 'done').any():
        import recovery_plot as rp
        try:
            r = rp.load(a.out)
            lines.append('wrote ' + rp.plot(r, os.path.join(a.out, 'recovery_forecast_snr.png'), rp.spans_of(r)))
        except Exception as e:                       # a figure problem must not hide the counts
            lines.append(f'recovery plot FAILED: {e!r}')
    if a.mode == 'synthetic' and a.set == 'benchmarks':   # the census set has no stored reference
        import benchmark
        try:
            benchmark.compare(False)
        except Exception as e:
            lines.append(f'compare table FAILED: {e!r}')
    txt = '\n'.join(lines)
    open(os.path.join(a.out, 'collect_report.txt'), 'w').write(txt + '\n')
    print(txt)
    json.dump(counts, open(os.path.join(a.out, 'collect_counts.json'), 'w'))


if __name__ == '__main__':
    main()
