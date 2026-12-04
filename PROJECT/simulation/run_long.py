"""
Long-run test of the heating/cooling hysteresis (NOTES.md 5.14): is the gap between the branches a lack of MC
steps, or metastability?

Each run CONTINUES an existing production run: it restarts (istart = 1) from that run's final configuration
runs/<branch>/TX.XX/newconf.data and runs 15x longer than the original production (3e8 moves = 6e5 sweeps).

  Prediction if the gap is a lack of steps: the metastable branch drifts onto the stable one.
  Prediction if it is metastability (nucleation barrier): both branches stay where they are, except possibly
  the runs at the edges of the loop.

Runs (10, all in parallel; why each one is there):
  T* = 1.6  heat    crystal where the crystal is stable (T < 1.79)            control: must not change
            quench  supercooled liquid where the crystal is stable            should crystallise if only short
  T* = 1.5  quench  coldest liquid that was still stationary (supercooling edge)  most likely to crystallise
  T* = 2.0  heat / quench   inside solid-liquid coexistence (1.79-2.47), assignment temperature
  T* = 2.3  heat / quench   inside coexistence, near the liquid side
  T* = 2.6  heat    superheated crystal where only the liquid is stable (T > 2.47)   should melt if only short
            quench  stable liquid                                             control: must not change
  T* = 2.7  heat    hottest crystal that survived (superheating edge)          most likely to melt

Usage (from PROJECT/simulation, after run_all.py has produced runs/):
  python run_long.py          long runs  -> runs/long/        (about 7 h with 10 runs in parallel)
  python run_long.py --test   same runs, tiny lengths -> runs_test/long/ (rehearsal, about 1 min)

Finished runs are skipped on relaunch (same resume rules as run_all.py).
"""
import argparse
import datetime
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

from run_all import COMMON, EXE, HERE, log, prevent_sleep, run_one   # same validated code path as run_all.py

# (branch of the source run, T*): every source is runs/<branch>/T<T>/newconf.data
LONG_RUNS = [
    ('heat', 1.6), ('quench', 1.6), ('quench', 1.5),
    ('heat', 2.0), ('quench', 2.0),
    ('heat', 2.3), ('quench', 2.3),
    ('heat', 2.6), ('quench', 2.6), ('heat', 2.7),
]
LENGTHS = dict(nequil=1_000_000, ncycl=300_000_000)     # 2e3 + 6e5 sweeps (original production: 4e4 sweeps)
TEST_LENGTHS = dict(nequil=50_000, ncycl=100_000)
SEED0 = 50000                                           # different from run_all.py (10000-40000)
WORKERS = len(LONG_RUNS)
SEC_PER_MOVE = 85.7e-6     # measured 2026-12-04: 10 restarts in parallel on this PC (46.5e-6 for one alone)

assert len(set(LONG_RUNS)) == len(LONG_RUNS)
assert LENGTHS['ncycl'] % COMMON['nsampk'] == 0 and TEST_LENGTHS['ncycl'] % COMMON['nsampk'] == 0
assert LENGTHS['nequil'] + LENGTHS['ncycl'] < 2**31 - 1      # Fortran default integer for the move counter


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--test', action='store_true', help='tiny run lengths into runs_test/long/')
    args = ap.parse_args()

    lengths = TEST_LENGTHS if args.test else LENGTHS
    src_root = HERE / 'runs'                                # long runs always continue the real runs
    root = HERE / ('runs_test' if args.test else 'runs') / 'long'
    root.mkdir(parents=True, exist_ok=True)
    logfile = root / 'run_long.log'
    if not EXE.exists():
        sys.exit(f"missing {EXE}: compile mcsolid.f90 first")
    sources = {(b, T): src_root / b / f'T{T:.2f}' / 'newconf.data' for b, T in LONG_RUNS}
    missing = [str(p) for p in sources.values() if not p.exists()]
    if missing:
        sys.exit("missing start configurations (run run_all.py first):\n  " + "\n  ".join(missing))

    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=HERE, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(['git', 'status', '--porcelain', '.'], cwd=HERE, capture_output=True, text=True).stdout.strip()
    moves = lengths['nequil'] + lengths['ncycl']
    eta_h = moves * SEC_PER_MOVE / 3600
    (root / 'run_config_long.json').write_text(json.dumps(dict(
        started=datetime.datetime.now().isoformat(timespec='seconds'), test=args.test,
        git_commit=commit, git_dirty=bool(dirty), exe_sha256=sha256(EXE),
        common=COMMON, lengths=lengths, seed0=SEED0, workers=WORKERS,
        runs=[dict(branch=b, T=T, seed=SEED0 + i, source=str(sources[(b, T)].relative_to(HERE)),
                   source_sha256=sha256(sources[(b, T)])) for i, (b, T) in enumerate(LONG_RUNS)]), indent=2))

    prevent_sleep()
    log(f"=== run_long {'TEST' if args.test else 'FULL'}: {len(LONG_RUNS)} runs in parallel, "
        f"{lengths['nequil']:.1e} + {lengths['ncycl']:.1e} moves each; expected about {eta_h:.1f} h "
        f"(until ~{datetime.datetime.now() + datetime.timedelta(hours=eta_h):%H:%M}) ===", logfile)

    errors = []
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futs = {pool.submit(run_one, root / f'{b}_T{T:.2f}', T, SEED0 + i, lengths, sources[(b, T)], logfile):
                f'{b} T{T}' for i, (b, T) in enumerate(LONG_RUNS)}
        for f in as_completed(futs):
            try:
                f.result()
            except Exception as e:
                errors.append(f"{futs[f]}: {e}")
                log(f"FAILED {futs[f]}: {e}", logfile)
    if errors:
        log(f"=== finished with {len(errors)} error(s) ===", logfile)
        for e in errors:
            log(f"  {e}", logfile)
        sys.exit(1)
    log("=== all long runs finished OK ===", logfile)


if __name__ == '__main__':
    main()
