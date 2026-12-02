"""Count the datasets (synthetic, census) or systems (dr4) a run will search, for
slurm/submit.sh's automatic time request. Prints one integer.

Usage (from the repository root):
  python -I slurm/count_items.py synthetic|census|fitset [--system A,B]
  python -I slurm/count_items.py dr4 --dr4-dir DIR [--systems ID ID ...]
    dr4: fit-set systems that have an epoch file <DIR>/<source_id>.csv (the others are
    skipped by validation/dr4_search.py in a few milliseconds)
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    args = sys.argv[1:]
    mode = args[0]
    opt = lambda k: args[args.index(k) + 1] if k in args else None   # noqa: E731
    if mode in ('synthetic', 'census', 'fitset'):
        sys.path.insert(0, os.path.join(ROOT, 'synthetic'))
        import benchmark
        benchmark.use_set(mode if mode != 'synthetic' else 'benchmarks')
        print(len(benchmark.datasets(benchmark.config(), opt('--system'))))
    elif mode == 'dr4':
        sys.path.insert(0, os.path.join(ROOT, 'validation'))
        import dr4_search
        tab = dr4_search.systems_table()
        if '--systems' in args:
            want = set(args[args.index('--systems') + 1:])
            tab = tab[tab.source_id.isin(want) | tab.name.isin(want)]
        d = opt('--dr4-dir')
        print(sum(os.path.exists(dr4_search.epoch_file(d, s)) for s in tab.source_id))
    else:
        sys.exit(f'unknown mode {mode}')


if __name__ == '__main__':
    main()
