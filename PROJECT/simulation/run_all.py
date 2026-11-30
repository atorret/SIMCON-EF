"""
Overnight driver for the solid-Ar MC project (mcsolid.exe).

Runs, all at rho* = 1.1, N = 500:
  heat/TX.XX     24 T*, each from the perfect fcc lattice              (istart = 0)
  melt/T6.00     melt the crystal at T* = 6 (liquid source)             (istart = 0)
  quench/TX.XX   24 T*, each from the T* = 6 liquid                     (istart = 1)
  chain/NN_TX.XX 14 T* from 4.0 down to 0.5, each from the previous one (istart = 1)

heat/ T* = 1, 2, 3, 4 are the runs required by the assignment.

Usage (from PROJECT/simulation):
  python run_all.py           full runs  -> runs/
  python run_all.py --test    same schedule, tiny lengths -> runs_test/ (rehearsal)

Finished runs (run.log contains the final 'Phi , sigma' line) are skipped, so the
script can be relaunched after an interruption. Unfinished run folders are wiped
and rerun from scratch.
"""
import argparse
import ctypes
import datetime
import hashlib
import json
import os
import shutil
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

# ----------------------------------------------------------------------------
# Configuration: every parameter of every run is here (recorded in run_config.json)
# ----------------------------------------------------------------------------
COMMON = dict(
    natoms=500,          # 4 * 5^3, fcc box of 5x5x5 cells
    sigma=3.405,         # A   (only used to write/read configurations in A)
    epsil=119.8,         # K
    rho=1.1,             # rho*
    deltax0=0.1,         # initial Delta* (tuned to 50 % acceptance during equilibration)
    nsamp=500,           # U, P, g(r) every sweep
    nsampk=5000,         # S(k), Phi every 10 sweeps (and equilibration log)
    kmax=20.0,           # 1/sigma, Bragg families (111)...(420)
)
LENGTHS = {
    # moves (1 sweep = 500 moves)
    'full':  dict(nequil=5_000_000, ncycl=20_000_000),   # 1e4 + 4e4 sweeps, ~20 min alone
    'chain': dict(nequil=2_000_000, ncycl=10_000_000),   # 4e3 + 2e4 sweeps, ~10 min alone
    'melt':  dict(nequil=4_000_000, ncycl=1_000_000),    # 8e3 + 2e3 sweeps, only needs to produce a liquid
}
# test: tiny runs, but the melt keeps its full length so the liquid check is really exercised
TEST_LENGTHS = {k: dict(nequil=100_000, ncycl=50_000) for k in LENGTHS}
TEST_LENGTHS['melt'] = LENGTHS['melt']

T_GRID = [0.5, 0.75, 1.0, 1.25, 1.5] + [round(1.6 + 0.1 * i, 2) for i in range(15)] + [3.25, 3.5, 3.75, 4.0]
T_CHAIN = [4.0, 3.5, 3.0, 2.8, 2.6, 2.4, 2.2, 2.0, 1.8, 1.6, 1.4, 1.2, 1.0, 0.5]
T_MELT = 6.0
PHI_LIQUID_MAX = 0.1     # melt run must end with <Phi> below this (liquid baseline ~0.04)

SEED0 = {'heat': 10000, 'quench': 20000, 'chain': 30000, 'melt': 40000}
WORKERS = 17             # pool for heat + quench; +1 dedicated thread for melt -> chain

HERE = Path(__file__).resolve().parent
EXE = HERE / 'mcsolid.exe'
DONE_MARK = 'Phi , sigma'

assert len(T_GRID) == 24 and len(set(T_GRID)) == 24, T_GRID
assert len(T_CHAIN) == 14 and T_CHAIN == sorted(T_CHAIN, reverse=True), T_CHAIN
assert max(T_GRID + T_CHAIN + [T_MELT]) < 10.0   # file names use f4.2 for T*

_print_lock = threading.Lock()


def log(msg, logfile):
    line = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S}  {msg}"
    with _print_lock:
        print(line, flush=True)
        with open(logfile, 'a', encoding='utf-8') as f:
            f.write(line + '\n')


def input_text(T, seed, lengths, istart):
    c = COMMON
    return (f"{lengths['ncycl']} {c['nsamp']} {lengths['nequil']}\n"
            f"{c['natoms']}\n"
            f"{T:.4f}d0\n"
            f"{c['sigma']}d0,{c['epsil']}d0\n"
            f"{c['deltax0']}d0\n"
            f"{c['rho']}d0\n"
            f"{seed}\n"
            f"{c['nsampk']} {c['kmax']}d0\n"
            f"{istart}\n")


def is_done(rundir):
    f = rundir / 'run.log'
    return f.exists() and DONE_MARK in f.read_text(encoding='utf-8', errors='replace')


def run_one(rundir, T, seed, lengths, oldconf, logfile):
    """Run mcsolid.exe in rundir. oldconf = None -> fcc start, else path of the start configuration."""
    istart = 0 if oldconf is None else 1
    inp = input_text(T, seed, lengths, istart)
    old_inp = rundir / 'mc-solid.data'
    if is_done(rundir) and old_inp.exists() and old_inp.read_text() == inp:
        log(f"skip (done)  {rundir.relative_to(HERE)}", logfile)
        return rundir
    if rundir.exists():
        shutil.rmtree(rundir)                       # stale partial run: mc-summary.dat is appended to
    rundir.mkdir(parents=True)
    if oldconf is not None:
        shutil.copyfile(oldconf, rundir / 'oldconf.data')
    (rundir / 'mc-solid.data').write_text(inp)
    log(f"start        {rundir.relative_to(HERE)}  (T*={T}, seed={seed}, istart={istart})", logfile)
    with open(rundir / 'run.log', 'w') as out:
        proc = subprocess.run([str(EXE)], cwd=rundir, stdout=out, stderr=subprocess.STDOUT)
    if not is_done(rundir):                         # gfortran STOP 'ERROR...' exits with code 0
        raise RuntimeError(f"{rundir.relative_to(HERE)} did not finish (exit {proc.returncode}); see run.log")
    log(f"done         {rundir.relative_to(HERE)}", logfile)
    return rundir


def mean_phi(rundir):
    """<Phi> from the last line of mc-summary.dat (column 'Phi')."""
    lines = (rundir / 'mc-summary.dat').read_text().splitlines()
    header = lines[0].lstrip('#').split()
    return float(lines[-1].split()[header.index('Phi')])


def prevent_sleep():
    if os.name == 'nt':   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED: no system sleep while this process runs
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--test', action='store_true', help='tiny run lengths into runs_test/')
    args = ap.parse_args()

    lengths = TEST_LENGTHS if args.test else LENGTHS
    root = HERE / ('runs_test' if args.test else 'runs')
    root.mkdir(exist_ok=True)
    logfile = root / 'run_all.log'
    if not EXE.exists():
        sys.exit(f"missing {EXE}: compile mcsolid.f90 first")

    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=HERE, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(['git', 'status', '--porcelain', '.'], cwd=HERE, capture_output=True, text=True).stdout.strip()
    (root / 'run_config.json').write_text(json.dumps(dict(
        started=datetime.datetime.now().isoformat(timespec='seconds'), test=args.test,
        git_commit=commit, git_dirty=bool(dirty),
        exe_sha256=hashlib.sha256(EXE.read_bytes()).hexdigest(),
        common=COMMON, lengths=lengths, T_grid=T_GRID, T_chain=T_CHAIN, T_melt=T_MELT,
        phi_liquid_max=PHI_LIQUID_MAX, seed0=SEED0, workers=WORKERS), indent=2))

    prevent_sleep()
    log(f"=== run_all {'TEST' if args.test else 'FULL'}: {len(T_GRID)} heat + 1 melt + "
        f"{len(T_GRID)} quench + {len(T_CHAIN)} chain runs, {WORKERS}+1 workers ===", logfile)

    errors = []
    melt_ok = threading.Event()
    melt_dir = root / 'melt' / f'T{T_MELT:.2f}'

    def melt_then_chain():
        """Dedicated thread: melt at T*=6, check it is liquid, then the sequential cooling chain."""
        try:
            run_one(melt_dir, T_MELT, SEED0['melt'], lengths['melt'], None, logfile)
            phi = mean_phi(melt_dir)
            if phi >= PHI_LIQUID_MAX:
                raise RuntimeError(f"melt run not liquid: <Phi> = {phi:.4f} >= {PHI_LIQUID_MAX}")
            log(f"melt OK: <Phi> = {phi:.4f}", logfile)
            melt_ok.set()
            src = melt_dir / 'newconf.data'
            for i, T in enumerate(T_CHAIN):
                d = run_one(root / 'chain' / f'{i + 1:02d}_T{T:.2f}', T, SEED0['chain'] + i,
                            lengths['chain'], src, logfile)
                src = d / 'newconf.data'
        except Exception as e:                       # report; heat runs keep going
            errors.append(f"melt/chain: {e}")
            log(f"FAILED melt/chain: {e}", logfile)
        finally:
            melt_ok.set()                            # unblock the quench submission either way

    chain_thread = threading.Thread(target=melt_then_chain)
    chain_thread.start()

    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futs = {pool.submit(run_one, root / 'heat' / f'T{T:.2f}', T, SEED0['heat'] + i,
                            lengths['full'], None, logfile): f'heat T{T}' for i, T in enumerate(T_GRID)}
        melt_ok.wait()
        if (melt_dir / 'newconf.data').exists() and not any(e.startswith('melt') for e in errors):
            for i, T in enumerate(T_GRID):
                futs[pool.submit(run_one, root / 'quench' / f'T{T:.2f}', T, SEED0['quench'] + i,
                                 lengths['full'], melt_dir / 'newconf.data', logfile)] = f'quench T{T}'
        else:
            log("quench runs NOT submitted (melt failed)", logfile)
        for f in as_completed(futs):
            try:
                f.result()
            except Exception as e:
                errors.append(f"{futs[f]}: {e}")
                log(f"FAILED {futs[f]}: {e}", logfile)

    chain_thread.join()
    if errors:
        log(f"=== finished with {len(errors)} error(s) ===", logfile)
        for e in errors:
            log(f"  {e}", logfile)
        sys.exit(1)
    log("=== all runs finished OK ===", logfile)


if __name__ == '__main__':
    main()
