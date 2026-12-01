#!/usr/bin/env python3
"""
run_analysis_fast.py - fast multicore Python/SciPy replacement for VMD in run_analysis.py.

Computes the exact same outputs into Plots/<Section>/ without invoking VMD:

    Energy.dat                    TS  TOTAL                (from NAMD logs)
    Temperature.dat               TS  TEMP                 (from NAMD logs)
    PresVSPressAvg.dat            TS  PRESSURE  PRESSAVG   (from NAMD logs)
    Area_per_lipid.dat            TS  XY box area / molecules per leaflet (Å²)
    G(r)/<pair>.dat, N(r)/<pair>.dat   (scipy.spatial.cKDTree with PBC)
    Hydrogen_bonds.dat, Hydrogen_bonds_per_water.dat  (water-water H-bonds; TS axis)

Includes Q3_CHOL (DMPC + cholesterol, charmm-Colesterol) and the optional
cholesterol hydroxyl pairs (O3_Ow, O3_Na), which are skipped automatically in
pure-DMPC systems.

Parallelizes across DCD frame chunks using ThreadPoolExecutor (cKDTree and NumPy
release the GIL) so all CPU cores are utilized even when analysing a single system,
while streaming frames with low memory usage.

Usage (from any folder):
    python Plots/run_analysis_fast.py                     # all 6 systems + PDF report
    python Plots/run_analysis_fast.py --only Step3 Q3_CHOL
    python Plots/run_analysis_fast.py --verify            # verify against existing Plots/ outputs
    python Plots/run_analysis_fast.py --verify --only Q2_N64 --base-only
    python Plots/run_analysis_fast.py --workers 8 --step 1
    python Plots/run_analysis_fast.py --ow-hw-step 10     # optional extra speedup on Ow_Hw
    python Plots/run_analysis_fast.py --hbonds-pbc        # apply PBC to H-bonds (VMD omits PBC)
"""
from __future__ import annotations

import argparse
import concurrent.futures
import math
import os
import re
import struct
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

# Prevent OpenBLAS/OMP from oversubscribing threads or reserving huge virtual memory
# when running parallel workers on Windows.
for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env, "1")

import numpy as np
from scipy.spatial import cKDTree

PLOTS_DIR = Path(__file__).resolve().parent
PROJECT_DIR = PLOTS_DIR.parent

# Section name in Plots/  ->  NAMD run folder (glob, relative to "Projecte Turri").
# "Step*" sections come first in make_plots.py, followed by Q1..Q3.
RUNS: dict[str, str] = {
    "Step3":    "charmm-ORG/charmm-gui-*/namd",             # 128 DMPC, 303.15 K
    "Q1_T283K": "charmm-ORG/charmm-gui-*/namd-TEMP-283",    # 128 DMPC, 283 K
    "Q1_T323K": "charmm-ORG/charmm-gui-*/namd-TEMP-323",    # 128 DMPC, 323 K
    "Q2_N64":   "charmm-N-64/charmm-gui-*/namd",            #  64 DMPC, 303.15 K
    "Q2_N192":  "charmm-N-192/charmm-gui-*/namd",           # 192 DMPC, 303.15 K
    "Q3_CHOL":  "charmm-Colesterol/charmm-gui-*/namd",      #  90 DMPC + 38 CHL1, 303.15 K
}

PSF_NAME = "step5_input.psf"
PDB_NAME = "step5_input.pdb"
DCD_NAME = "step7_production.dcd"
XST_NAME = "step7_production.xst"
# Membrane molecules and head atom whose z sign identifies the leaflet.
LIPID_HEADS = {"DMPC": "P", "CHL1": "O3"}
LOG_NAMES = ("output.log", "step7_production.out")
PART_RE = re.compile(r"^step7\.(\d+)_production\.dcd$")

LOG_OUTPUTS = {
    "Energy.dat": ("TOTAL",),
    "Temperature.dat": ("TEMP",),
    "PresVSPressAvg.dat": ("PRESSURE", "PRESSAVG"),
}

# g(r) settings matching vmd_analysis.tcl (VMD uses int(round(rmax/delta)) + 1 bins)
GOFR_DELTA = 0.1
GOFR_RMAX = 10.0
GOFR_NBINS = int(round(GOFR_RMAX / GOFR_DELTA)) + 1   # 101 bins: 0.05 .. 10.05 Å

# Pair definitions: (name, sel1_spec, sel2_spec)
# Each spec is ("type", atom_type) or ("resname_name", (resname, atom_name)).
PAIRS: list[tuple[str, tuple, tuple]] = [
    ("Ow_Hw", ("type", "OT"),  ("type", "HT")),
    ("Ow_Na", ("type", "OT"),  ("type", "SOD")),
    ("Hw_Cl", ("type", "HT"),  ("type", "CLA")),
    ("N_Na",  ("type", "NTL"), ("type", "SOD")),
    ("N_Cl",  ("type", "NTL"), ("type", "CLA")),
    ("P_Na",  ("type", "PL"),  ("type", "SOD")),
    ("P_Cl",  ("type", "PL"),  ("type", "CLA")),
    # Cholesterol hydroxyl pairs (skipped automatically if CHL1/O3 is absent)
    ("O3_Ow", ("resname_name", ("CHL1", "O3")), ("type", "OT")),
    ("O3_Na", ("resname_name", ("CHL1", "O3")), ("type", "SOD")),
]

# Intramolecular removal: {pair_name: (r_cut, n_intra)}
INTRA: dict[str, tuple[float, int]] = {
    "Ow_Hw": (1.2, 2),
}

# Water-water H-bond criteria matching VMD's hbonds plugin (-dist 3.6 -ang 30)
HB_DIST = 3.6
HB_ANGLE_DEG = 30.0
HB_COS_MIN = -math.cos(math.radians(HB_ANGLE_DEG))    # cos(angle(D-H-A)) <= -cos(30°)

# Extra membrane observable settings
TIMESTEP_FS = 2.0
NS_PER_STEP = TIMESTEP_FS * 1e-6
Z_DENS_HALF = 45.0     # density profile range [-45, +45] Å
Z_DENS_DELTA = 0.5     # bin width (Å)
Z_DENS_NBINS = int(round(2 * Z_DENS_HALF / Z_DENS_DELTA))
PN_ANGLE_DELTA = 2.0   # P-N tilt angle bin width (deg)
PN_ANGLE_NBINS = int(round(180.0 / PN_ANGLE_DELTA))
SN1_CARBONS = [f"C3{k}" for k in range(2, 15)]   # C32..C314
SN2_CARBONS = [f"C2{k}" for k in range(2, 15)]   # C22..C214
TAIL_CENTER_NAMES = {f"C2{k}" for k in range(10, 15)} | {f"C3{k}" for k in range(10, 15)}
ALL_TAIL_CARBON_NAMES = set(SN1_CARBONS) | set(SN2_CARBONS)


# --------------------------------------------------------------------------
# Run discovery & NAMD logs (compatible with run_analysis.py)
# --------------------------------------------------------------------------
def resolve_run(pattern: str) -> Path | None:
    p = Path(pattern)
    if not p.is_absolute():
        matches = sorted(PROJECT_DIR.glob(pattern))
        return matches[0] if matches else None
    return p if p.exists() else None


def find_log(run: Path) -> Path | None:
    for name in LOG_NAMES:
        if (run / name).is_file():
            return run / name
    return None


def log_problem(log: Path) -> str:
    text = log.read_text(errors="replace")
    if "FATAL ERROR" in text:
        return f"{log.name} contains FATAL ERROR"
    if "WallClock:" not in text:
        return f"still running or interrupted ({log.name} has no WallClock line)"
    return ""


def check_run(run: Path | None) -> tuple[bool, str]:
    if run is None or not run.is_dir():
        return False, "folder not found"
    missing = [n for n in (PSF_NAME, DCD_NAME) if not (run / n).is_file()]
    log = find_log(run)
    if log is None:
        missing.append(" or ".join(LOG_NAMES))
    if missing:
        return False, "not simulated yet (missing " + ", ".join(missing) + ")"
    why = log_problem(log)
    return (False, "production " + why) if why else (True, "")


def production_parts(
    run: Path, base_only: bool = False, max_parts: int | None = None
) -> list[tuple[Path, Path]]:
    parts = [(run / DCD_NAME, find_log(run))]
    if base_only or max_parts == 1:
        return parts
    found = sorted(
        (int(m.group(1)), p)
        for p in run.glob("step7.*_production.dcd")
        if (m := PART_RE.match(p.name))
    )
    for expected, (k, dcd) in enumerate(found, start=1):
        if max_parts is not None and len(parts) >= max_parts:
            break
        log = run / f"step7.{k}_production.log"
        why = (
            "missing part before it"
            if k != expected
            else (f"{log.name} missing" if not log.is_file() else log_problem(log))
        )
        if why:
            print(f"    parts: stopping before step7.{k}_production ({why})")
            break
        parts.append((dcd, log))
    return parts


def parse_namd_log(log: Path) -> tuple[list[str], list[list[str]]]:
    titles: list[str] = []
    rows: list[list[str]] = []
    for line in log.read_text(errors="replace").splitlines():
        if line.startswith("ETITLE:") and not titles:
            titles = line.split()[1:]
        elif line.startswith("ENERGY:"):
            rows.append(line.split()[1:])
    if not titles or not rows:
        raise ValueError(f"no ETITLE/ENERGY lines in {log}")
    return titles, rows


def write_log_data(logs: list[Path], out: Path) -> None:
    picked: dict[str, list[list[str]]] = {f: [] for f in LOG_OUTPUTS}
    seen: set[int] = set()
    for log in logs:
        titles, rows = parse_namd_log(log)
        ts_i = titles.index("TS")
        idx = {f: [ts_i] + [titles.index(c) for c in cols] for f, cols in LOG_OUTPUTS.items()}
        for r in rows:
            ts = int(float(r[ts_i]))
            if ts in seen:
                continue
            seen.add(ts)
            for f in LOG_OUTPUTS:
                picked[f].append([r[i] for i in idx[f]])
    for f, rows in picked.items():
        (out / f).write_text("".join(" ".join(r) + "\n" for r in rows))
    print(
        f"    log: {len(seen)} energy rows from {', '.join(l.name for l in logs)} -> "
        + ", ".join(LOG_OUTPUTS)
    )


# --------------------------------------------------------------------------
# PSF & PDB parsing
# --------------------------------------------------------------------------
@dataclass
class Topology:
    natom: int
    selections: dict[tuple, np.ndarray]
    water_o: np.ndarray
    water_h1: np.ndarray
    water_h2: np.ndarray
    dmpc_p: np.ndarray
    dmpc_n: np.ndarray
    tail_center: np.ndarray
    tail_carbons: np.ndarray
    chl_o3: np.ndarray
    sn1_ch: list[tuple[np.ndarray, np.ndarray]]
    sn2_ch: list[tuple[np.ndarray, np.ndarray]]


def parse_psf(psf: Path) -> Topology:
    """Parse atom metadata and C-H acyl bonds from a CHARMM/NAMD PSF."""
    lines = psf.read_text(errors="replace").splitlines()
    try:
        i0 = next(i for i, l in enumerate(lines) if "!NATOM" in l)
    except StopIteration as exc:
        raise ValueError(f"no !NATOM section in {psf}") from exc
    natom = int(lines[i0].split()[0])

    # Collect indices for each selection spec and group TIP3/DMPC atoms by residue
    needed_specs: set[tuple] = set()
    for _, s1, s2 in PAIRS:
        needed_specs.add(s1)
        needed_specs.add(s2)

    spec_buckets: dict[tuple, list[int]] = {s: [] for s in needed_specs}
    waters: dict[tuple[str, str], list[int]] = {}
    water_order: list[tuple[str, str]] = []
    dmpc_pn: dict[tuple[str, str], list[int]] = {}
    dmpc_order: list[tuple[str, str]] = []
    tail_center: list[int] = []
    tail_carbons: list[int] = []
    chl_o3: list[int] = []

    atom_resname = [""] * natom
    atom_name = [""] * natom

    for idx, line in enumerate(lines[i0 + 1 : i0 + 1 + natom]):
        parts = line.split()
        segid, resid, resname, aname, atype = parts[1], parts[2], parts[3], parts[4], parts[5]
        atom_resname[idx] = resname
        atom_name[idx] = aname

        tkey = ("type", atype)
        if tkey in spec_buckets:
            spec_buckets[tkey].append(idx)
        rnkey = ("resname_name", (resname, aname))
        if rnkey in spec_buckets:
            spec_buckets[rnkey].append(idx)

        if resname == "TIP3":
            wkey = (segid, resid)
            if wkey not in waters:
                waters[wkey] = [-1, -1, -1]
                water_order.append(wkey)
            entry = waters[wkey]
            if atype == "OT":
                entry[0] = idx
            elif atype == "HT":
                if entry[1] == -1:
                    entry[1] = idx
                else:
                    entry[2] = idx
        elif resname == "DMPC":
            dkey = (segid, resid)
            if aname in ("P", "N"):
                if dkey not in dmpc_pn:
                    dmpc_pn[dkey] = [-1, -1]
                    dmpc_order.append(dkey)
                dmpc_pn[dkey][0 if aname == "P" else 1] = idx
            if aname in TAIL_CENTER_NAMES:
                tail_center.append(idx)
            if aname in ALL_TAIL_CARBON_NAMES:
                tail_carbons.append(idx)
        elif resname == "CHL1" and aname == "O3":
            chl_o3.append(idx)

    # Parse !NBOND to extract exact C-H pairs along DMPC sn-1 (C32..C314) and sn-2 (C22..C214)
    sn1_map = {name: i for i, name in enumerate(SN1_CARBONS)}
    sn2_map = {name: i for i, name in enumerate(SN2_CARBONS)}
    sn1_pairs: list[tuple[list[int], list[int]]] = [([], []) for _ in SN1_CARBONS]
    sn2_pairs: list[tuple[list[int], list[int]]] = [([], []) for _ in SN2_CARBONS]

    ib = next((i for i in range(i0 + 1 + natom, len(lines)) if "!NBOND" in lines[i]), None)
    if ib is not None:
        nbond = int(lines[ib].split()[0])
        tokens: list[int] = []
        for line in lines[ib + 1 :]:
            if "!" in line:
                break
            if line.strip():
                tokens.extend(int(x) for x in line.split())
                if len(tokens) >= 2 * nbond:
                    break
        for k in range(0, min(len(tokens), 2 * nbond), 2):
            a = tokens[k] - 1
            b = tokens[k + 1] - 1
            if atom_resname[a] != "DMPC" or atom_resname[b] != "DMPC":
                continue
            na, nb = atom_name[a], atom_name[b]
            if na in sn1_map and nb.startswith("H"):
                sn1_pairs[sn1_map[na]][0].append(a)
                sn1_pairs[sn1_map[na]][1].append(b)
            elif nb in sn1_map and na.startswith("H"):
                sn1_pairs[sn1_map[nb]][0].append(b)
                sn1_pairs[sn1_map[nb]][1].append(a)
            elif na in sn2_map and nb.startswith("H"):
                sn2_pairs[sn2_map[na]][0].append(a)
                sn2_pairs[sn2_map[na]][1].append(b)
            elif nb in sn2_map and na.startswith("H"):
                sn2_pairs[sn2_map[nb]][0].append(b)
                sn2_pairs[sn2_map[nb]][1].append(a)

    selections = {k: np.asarray(v, dtype=np.int64) for k, v in spec_buckets.items()}
    o_list, h1_list, h2_list = [], [], []
    for wkey in water_order:
        o_i, h1_i, h2_i = waters[wkey]
        if o_i >= 0 and h1_i >= 0 and h2_i >= 0:
            o_list.append(o_i)
            h1_list.append(h1_i)
            h2_list.append(h2_i)

    p_list, n_list = [], []
    for dkey in dmpc_order:
        p_i, n_i = dmpc_pn[dkey]
        if p_i >= 0 and n_i >= 0:
            p_list.append(p_i)
            n_list.append(n_i)

    return Topology(
        natom=natom,
        selections=selections,
        water_o=np.asarray(o_list, dtype=np.int64),
        water_h1=np.asarray(h1_list, dtype=np.int64),
        water_h2=np.asarray(h2_list, dtype=np.int64),
        dmpc_p=np.asarray(p_list, dtype=np.int64),
        dmpc_n=np.asarray(n_list, dtype=np.int64),
        tail_center=np.asarray(tail_center, dtype=np.int64),
        tail_carbons=np.asarray(tail_carbons, dtype=np.int64),
        chl_o3=np.asarray(chl_o3, dtype=np.int64),
        sn1_ch=[(np.asarray(c, dtype=np.int64), np.asarray(h, dtype=np.int64)) for c, h in sn1_pairs],
        sn2_ch=[(np.asarray(c, dtype=np.int64), np.asarray(h, dtype=np.int64)) for c, h in sn2_pairs],
    )


def lipids_per_leaflet(pdb: Path) -> tuple[int, int]:
    upper = lower = 0
    for line in pdb.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if LIPID_HEADS.get(line[17:21].strip()) != line[12:16].strip():
            continue
        if float(line[46:54]) > 0:
            upper += 1
        else:
            lower += 1
    return upper, lower


def xy_area_from_xst(xst: Path) -> tuple[list[tuple[int, float]], int]:
    rows, bad = [], 0
    for line in xst.read_text(errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        try:
            v = line.split()
            step, ax, ay, bx, by = int(float(v[0])), *map(float, (v[1], v[2], v[4], v[5]))
        except (ValueError, IndexError):
            bad += 1
            continue
        rows.append((step, abs(ax * by - ay * bx)))
    return rows, bad


# --------------------------------------------------------------------------
# Binary DCD header & single-pass scan
# --------------------------------------------------------------------------
@dataclass
class DcdInfo:
    path: Path
    nset_header: int
    natom: int
    data_offset: int
    frame_bytes: int
    valid_steps: list[int]
    xy_areas: list[float]


def scan_dcd(dcd: Path) -> DcdInfo:
    """Scan a DCD once to get frame layout, valid steps, and XY areas."""
    steps: list[int] = []
    areas: list[float] = []
    with open(dcd, "rb") as fh:
        def record() -> bytes:
            raw = fh.read(4)
            if len(raw) < 4:
                raise ValueError(f"truncated header in {dcd.name}")
            (n,) = struct.unpack("<i", raw)
            data = fh.read(n)
            fh.read(4)
            return data

        head = record()
        if head[:4] != b"CORD":
            raise ValueError(f"{dcd.name} is not a DCD file")
        icntrl = struct.unpack("<20i", head[4:84])
        nset, istart, nsavc, has_cell = icntrl[0], icntrl[1], icntrl[2], icntrl[10]
        if not has_cell:
            raise ValueError(f"{dcd.name} has no unit cell data")
        record()                                         # title
        (natom,) = struct.unpack("<i", record())
        data_offset = fh.tell()
        cell_bytes = 4 + 48 + 4
        coord_bytes = 3 * (4 + 4 * natom + 4)
        frame_bytes = cell_bytes + coord_bytes

        for i in range(nset):
            raw = fh.read(4)
            if len(raw) < 4:
                break
            cell_raw = fh.read(48)
            if len(cell_raw) < 48:
                break
            cell = struct.unpack("<6d", cell_raw)
            fh.read(4)
            a, gamma, b = cell[0], cell[1], cell[2]
            if a <= 0 or b <= 0:
                break
            sin_g = (
                math.sqrt(max(0.0, 1.0 - gamma * gamma))
                if abs(gamma) <= 1.0
                else math.sin(math.radians(gamma))
            )
            steps.append(istart + i * nsavc)
            areas.append(a * b * sin_g)
            fh.seek(coord_bytes, 1)

    return DcdInfo(
        path=dcd,
        nset_header=nset,
        natom=natom,
        data_offset=data_offset,
        frame_bytes=frame_bytes,
        valid_steps=steps,
        xy_areas=areas,
    )


def write_area_per_lipid(run: Path, out: Path, dcd_infos: list[DcdInfo]) -> None:
    target = out / "Area_per_lipid.dat"
    target.unlink(missing_ok=True)
    pdb = run / PDB_NAME
    if not pdb.is_file():
        print(f"    area: skipped ({PDB_NAME} missing)")
        return
    upper, lower = lipids_per_leaflet(pdb)
    if upper == 0 or lower == 0:
        print(f"    area: skipped (found {upper} upper / {lower} lower {'/'.join(LIPID_HEADS)})")
        return
    n_leaflet = (upper + lower) / 2

    rows: list[tuple[int, float]] = []
    seen: set[int] = set()
    source = ", ".join(d.path.name for d in dcd_infos)
    for info in dcd_infos:
        for s, a in zip(info.valid_steps, info.xy_areas):
            if s not in seen:
                seen.add(s)
                rows.append((s, a))
    if not rows and (run / XST_NAME).is_file():
        rows, bad = xy_area_from_xst(run / XST_NAME)
        source = XST_NAME
        if bad:
            print(f"    area: {bad} unreadable line(s) in {XST_NAME}")
    if not rows:
        print("    area: skipped (no readable box in the DCD or the XST)")
        return

    target.write_text("".join(f"{s} {area / n_leaflet:.4f}\n" for s, area in rows))
    note = "" if upper == lower else f" (unequal leaflets: {upper}/{lower}, using the mean)"
    print(
        f"    area: {len(rows)} boxes from {source}, {upper}+{lower} lipids -> "
        f"Area_per_lipid.dat{note}"
    )


# --------------------------------------------------------------------------
# Fast multicore g(r), N(r), and H-bonds worker
# --------------------------------------------------------------------------
def _wrap_box(coords: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Wrap coordinates strictly into [0, box) for scipy.spatial.cKDTree."""
    w = np.mod(coords, box)
    w[w >= box] = 0.0
    return w


def _is_orthorhombic(gamma: float, beta: float, alpha: float) -> bool:
    def is_90(v: float) -> bool:
        return abs(v) < 1e-4 if abs(v) <= 1.0 else abs(v - 90.0) < 1e-3
    return is_90(gamma) and is_90(beta) and is_90(alpha)


def _count_water_hbonds(
    o_coords: np.ndarray,
    h1_coords: np.ndarray,
    h2_coords: np.ndarray,
    box: np.ndarray,
    use_pbc: bool,
) -> int:
    """Count water-water H-bonds matching VMD's hbonds plugin geometry.

    Criteria: |r_A - r_D| <= HB_DIST (3.6 Å) and 180° - angle(D-H-A) <= HB_ANGLE_DEG (30°),
    i.e. cos(angle(D-H-A)) <= -cos(30°).
    """
    if len(o_coords) < 2:
        return 0
    if use_pbc:
        o_wrapped = _wrap_box(o_coords, box)
        tree = cKDTree(o_wrapped, boxsize=box)
    else:
        tree = cKDTree(o_coords)

    pairs = tree.query_pairs(HB_DIST, output_type="ndarray")
    if len(pairs) == 0:
        return 0

    # Check both donor->acceptor orientations: (i -> j) and (j -> i)
    don = np.concatenate((pairs[:, 0], pairs[:, 1]))
    acc = np.concatenate((pairs[:, 1], pairs[:, 0]))
    o_don = o_coords[don]
    o_acc = o_coords[acc]

    total = 0
    for h_arr in (h1_coords, h2_coords):
        h_pos = h_arr[don]
        v_hd = o_don - h_pos
        v_ha = o_acc - h_pos
        if use_pbc:
            v_hd -= box * np.rint(v_hd / box)
            v_ha -= box * np.rint(v_ha / box)
        dot = np.einsum("ij,ij->i", v_hd, v_ha)
        # cos(theta) = dot / (|v_hd|*|v_ha|) <= HB_COS_MIN (< 0)
        # Since HB_COS_MIN < 0, valid pairs must have dot < 0 and dot^2 >= cos_min^2 * |v_hd|^2 * |v_ha|^2
        neg = dot < 0.0
        if not np.any(neg):
            continue
        dot_n = dot[neg]
        d2_hd = np.einsum("ij,ij->i", v_hd[neg], v_hd[neg])
        d2_ha = np.einsum("ij,ij->i", v_ha[neg], v_ha[neg])
        total += int(np.sum((dot_n * dot_n) >= (HB_COS_MIN * HB_COS_MIN) * d2_hd * d2_ha))
    return total


def _compute_lateral_msd(
    dmpc_xy_frames: np.ndarray,
    chl_xy_frames: np.ndarray | None,
    box_xy_frames: np.ndarray,
    steps: list[int],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute COM-corrected 2D lateral MSD (Å²) for DMPC (and CHL1 if present)."""
    nframes = len(steps)
    if nframes < 2:
        return np.zeros(0), np.zeros(0), np.zeros(0)

    def unwrap_steps(pos: np.ndarray) -> np.ndarray:
        # pos: (T, N, 2); frame-to-frame minimum-image increments
        dpos = np.diff(pos, axis=0)
        b = box_xy_frames[1:, None, :]
        dpos -= b * np.rint(dpos / b)
        return dpos

    d_dmpc = unwrap_steps(dmpc_xy_frames)
    if chl_xy_frames is not None and chl_xy_frames.shape[1] > 0:
        d_chl = unwrap_steps(chl_xy_frames)
        # Bilayer COM drift from all membrane molecules (DMPC + CHL1)
        all_d = np.concatenate((d_dmpc, d_chl), axis=1)
        com_d = np.mean(all_d, axis=1, keepdims=True)
        d_dmpc = d_dmpc - com_d
        d_chl = d_chl - com_d
        u_chl = np.zeros_like(chl_xy_frames, dtype=np.float64)
        u_chl[1:] = np.cumsum(d_chl, axis=0)
    else:
        com_d = np.mean(d_dmpc, axis=1, keepdims=True)
        d_dmpc = d_dmpc - com_d
        u_chl = None

    u_dmpc = np.zeros_like(dmpc_xy_frames, dtype=np.float64)
    u_dmpc[1:] = np.cumsum(d_dmpc, axis=0)

    # Time-origin averaged MSD for lags 1 .. max_lag (up to half the trajectory)
    dt_ns = float(np.median(np.diff(steps))) * NS_PER_STEP
    max_lag = min(nframes // 2, 1000)
    lags = np.arange(1, max_lag + 1, dtype=np.int64)
    lag_ns = lags * dt_ns

    def msd_from_unwrapped(u: np.ndarray) -> np.ndarray:
        out = np.empty(len(lags), dtype=np.float64)
        for i, lag in enumerate(lags):
            diff = u[lag:] - u[:-lag]
            out[i] = float(np.mean(diff[:, :, 0] ** 2 + diff[:, :, 1] ** 2))
        return out

    msd_dmpc = msd_from_unwrapped(u_dmpc)
    msd_chl = msd_from_unwrapped(u_chl) if u_chl is not None else np.zeros_like(msd_dmpc)
    return lag_ns, msd_dmpc, msd_chl


def _process_chunk(task: dict) -> dict:
    """Worker: stream a slice of frames from one DCD and accumulate g(r), H-bonds, and extra observables."""
    dcd_path: Path = task["dcd"]
    data_offset: int = task["data_offset"]
    frame_bytes: int = task["frame_bytes"]
    natom: int = task["natom"]
    frame_indices: list[int] = task["frame_indices"]
    frame_steps: list[int] = task["frame_steps"]
    global_frame_pos: list[int] = task["global_frame_pos"]
    equil_start: int = task["equil_start"]
    active_pairs: list[tuple[str, tuple, tuple]] = task["active_pairs"]
    topo: Topology = task["topo"]
    selections = topo.selections
    water_o = topo.water_o
    water_h1 = topo.water_h1
    water_h2 = topo.water_h2
    ow_hw_step: int = task["ow_hw_step"]
    hbonds_pbc: bool = task["hbonds_pbc"]
    compute_extra: bool = task["compute_extra"]

    nbins = GOFR_NBINS
    delta = GOFR_DELTA
    rmax_bin = nbins * delta
    inv_delta = 1.0 / delta

    hist_counts = {name: np.zeros(nbins, dtype=np.float64) for name, _, _ in active_pairs}
    hist_vol = {name: np.zeros(nbins, dtype=np.float64) for name, _, _ in active_pairs}
    pair_nframes = {name: 0 for name, _, _ in active_pairs}
    hb_results: list[tuple[int, int]] = []

    # Extra observable accumulators
    thick_results: list[tuple[int, float]] = []
    sn1_cos2 = np.zeros(len(SN1_CARBONS), dtype=np.float64)
    sn2_cos2 = np.zeros(len(SN2_CARBONS), dtype=np.float64)
    z_dens_species = ("water", "tails", "P", "N", "Na", "Cl", "CHL1_O3")
    dens_accum = {k: np.zeros(Z_DENS_NBINS, dtype=np.float64) for k in z_dens_species}
    pn_hist = np.zeros(PN_ANGLE_NBINS, dtype=np.float64)
    pn_sum = 0.0
    pn_cnt = 0
    equil_nframes = 0
    dmpc_xy_list: list[np.ndarray] = []
    chl_xy_list: list[np.ndarray] = []
    box_xy_list: list[np.ndarray] = []

    dens_idx = {
        "water": water_o,
        "tails": topo.tail_carbons,
        "P": topo.dmpc_p,
        "N": topo.dmpc_n,
        "Na": selections[("type", "SOD")],
        "Cl": selections[("type", "CLA")],
        "CHL1_O3": topo.chl_o3,
    }
    inv_z_delta = 1.0 / Z_DENS_DELTA
    inv_pn_delta = 1.0 / PN_ANGLE_DELTA
    has_chl = len(topo.chl_o3) > 0
    has_dmpc = len(topo.dmpc_p) > 0
    center_idx = topo.tail_center if len(topo.tail_center) > 0 else topo.dmpc_p

    coord_read_bytes = 4 * natom

    with open(dcd_path, "rb") as fh:
        for f_idx, md_step, g_pos in zip(frame_indices, frame_steps, global_frame_pos):
            fh.seek(data_offset + f_idx * frame_bytes)
            fh.read(4)
            cell = struct.unpack("<6d", fh.read(48))
            fh.read(4)
            lx, gamma, ly, beta, alpha, lz = cell
            if not _is_orthorhombic(gamma, beta, alpha):
                raise ValueError(
                    f"Non-orthorhombic cell in {dcd_path.name} frame {f_idx}: "
                    f"angles=({alpha}, {beta}, {gamma})"
                )
            box = np.array([lx, ly, lz], dtype=np.float64)
            vol = lx * ly * lz

            fh.read(4)
            x = np.frombuffer(fh.read(coord_read_bytes), dtype="<f4")
            fh.read(4)
            fh.read(4)
            y = np.frombuffer(fh.read(coord_read_bytes), dtype="<f4")
            fh.read(4)
            fh.read(4)
            z = np.frombuffer(fh.read(coord_read_bytes), dtype="<f4")
            fh.read(4)

            coords = np.empty((natom, 3), dtype=np.float64)
            coords[:, 0] = x
            coords[:, 1] = y
            coords[:, 2] = z

            # Build periodic cKDTrees lazily so each atom selection tree is built at most once/frame
            do_ow_hw = (g_pos % ow_hw_step == 0)
            trees: dict[tuple, cKDTree] = {}

            def get_tree(spec: tuple) -> cKDTree:
                t = trees.get(spec)
                if t is None:
                    pts = _wrap_box(coords[selections[spec]], box)
                    t = cKDTree(pts, leafsize=16, boxsize=box)
                    trees[spec] = t
                return t

            for pname, s1, s2 in active_pairs:
                if pname == "Ow_Hw" and not do_ow_hw:
                    continue
                t1 = get_tree(s1)
                t2 = get_tree(s2)
                res = t1.sparse_distance_matrix(
                    t2, max_distance=rmax_bin, output_type="ndarray"
                )
                if len(res):
                    d = res["v"]
                    if s1 == s2:
                        d = d[d > 0.0]
                    bins = (d * inv_delta).astype(np.int64)
                    bins = bins[(bins >= 0) & (bins < nbins)]
                    if len(bins):
                        cnt = np.bincount(bins, minlength=nbins)
                        hist_counts[pname] += cnt
                        hist_vol[pname] += cnt * vol
                pair_nframes[pname] += 1

            # Water-water H-bonds
            hb_count = _count_water_hbonds(
                coords[water_o],
                coords[water_h1],
                coords[water_h2],
                box,
                use_pbc=hbonds_pbc,
            )
            hb_results.append((md_step, hb_count))

            # Extra membrane observables
            if compute_extra and has_dmpc:
                # PBC-safe circular mean of hydrophobic tail core to center bilayer at z = 0
                theta_z = (2.0 * math.pi / lz) * coords[center_idx, 2]
                z_center = (
                    math.atan2(float(np.mean(np.sin(theta_z))), float(np.mean(np.cos(theta_z))))
                    * (lz / (2.0 * math.pi))
                )
                zc = coords[:, 2] - z_center
                zc -= lz * np.rint(zc / lz)

                # Bilayer P-P thickness
                zp = zc[topo.dmpc_p]
                up = zp > 0.0
                lo = ~up
                if np.any(up) and np.any(lo):
                    d_hh = float(np.mean(zp[up]) - np.mean(zp[lo]))
                else:
                    d_hh = float("nan")
                thick_results.append((md_step, d_hh))

                # Save compact XY headgroup positions for 2D MSD
                dmpc_xy_list.append(coords[topo.dmpc_p, :2].astype(np.float32))
                if has_chl:
                    chl_xy_list.append(coords[topo.chl_o3, :2].astype(np.float32))
                box_xy_list.append(np.array([lx, ly], dtype=np.float32))

                # Equilibrated structural profiles (after first 10% equilibration)
                if g_pos >= equil_start:
                    equil_nframes += 1

                    # Acyl chain deuterium order parameters |S_CD|
                    for k, (c_i, h_i) in enumerate(topo.sn1_ch):
                        if len(c_i):
                            v = coords[h_i] - coords[c_i]
                            v -= box * np.rint(v / box)
                            sn1_cos2[k] += float(np.mean((v[:, 2] ** 2) / np.einsum("ij,ij->i", v, v)))
                    for k, (c_i, h_i) in enumerate(topo.sn2_ch):
                        if len(c_i):
                            v = coords[h_i] - coords[c_i]
                            v -= box * np.rint(v / box)
                            sn2_cos2[k] += float(np.mean((v[:, 2] ** 2) / np.einsum("ij,ij->i", v, v)))

                    # Number density profiles rho(z) in nm^-3
                    slab_vol_nm3 = lx * ly * Z_DENS_DELTA * 1e-3
                    for sp, idx_arr in dens_idx.items():
                        if len(idx_arr) == 0:
                            continue
                        zb = ((zc[idx_arr] + Z_DENS_HALF) * inv_z_delta).astype(np.int64)
                        zb = zb[(zb >= 0) & (zb < Z_DENS_NBINS)]
                        if len(zb):
                            dens_accum[sp] += np.bincount(zb, minlength=Z_DENS_NBINS) / slab_vol_nm3

                    # P -> N dipole tilt angle relative to outward leaflet normal
                    vpn = coords[topo.dmpc_n] - coords[topo.dmpc_p]
                    vpn -= box * np.rint(vpn / box)
                    norm_pn = np.linalg.norm(vpn, axis=1)
                    sign = np.where(zp >= 0.0, 1.0, -1.0)
                    cos_pn = np.clip(sign * vpn[:, 2] / norm_pn, -1.0, 1.0)
                    ang_pn = np.degrees(np.arccos(cos_pn))
                    pn_sum += float(np.sum(ang_pn))
                    pn_cnt += len(ang_pn)
                    ab = (ang_pn * inv_pn_delta).astype(np.int64)
                    ab = np.clip(ab, 0, PN_ANGLE_NBINS - 1)
                    pn_hist += np.bincount(ab, minlength=PN_ANGLE_NBINS)

    return {
        "hist_counts": hist_counts,
        "hist_vol": hist_vol,
        "pair_nframes": pair_nframes,
        "hb_results": hb_results,
        "thick_results": thick_results,
        "sn1_cos2": sn1_cos2,
        "sn2_cos2": sn2_cos2,
        "dens_accum": dens_accum,
        "pn_hist": pn_hist,
        "pn_sum": pn_sum,
        "pn_cnt": pn_cnt,
        "equil_nframes": equil_nframes,
        "dmpc_xy": np.stack(dmpc_xy_list, axis=0) if dmpc_xy_list else None,
        "chl_xy": np.stack(chl_xy_list, axis=0) if chl_xy_list else None,
        "box_xy": np.stack(box_xy_list, axis=0) if box_xy_list else None,
    }


def write_columns(path: Path, xs: np.ndarray, ys: np.ndarray) -> None:
    path.write_text("".join(f"{float(x)} {float(y)}\n" for x, y in zip(xs, ys)))


def run_trajectory_analysis(
    run: Path,
    out: Path,
    dcd_infos: list[DcdInfo],
    step: int,
    ow_hw_step: int,
    hbonds_pbc: bool,
    workers: int,
    compute_extra: bool = True,
) -> bool:
    t0 = time.time()
    topo = parse_psf(run / PSF_NAME)

    # Clear old g(r) / N(r) files so stale pairs never linger
    for sub in ("G(r)", "N(r)"):
        subdir = out / sub
        subdir.mkdir(parents=True, exist_ok=True)
        for f in subdir.glob("*.dat"):
            f.unlink()

    active_pairs: list[tuple[str, tuple, tuple]] = []
    for pname, s1, s2 in PAIRS:
        na, nb = len(topo.selections[s1]), len(topo.selections[s2])
        if na == 0 or nb == 0:
            if pname not in ("O3_Ow", "O3_Na"):
                print(f"    fast: WARNING {pname} skipped (empty selection: {na} x {nb})")
            continue
        active_pairs.append((pname, s1, s2))

    # Build frame work chunks across all DCDs
    total_frames = sum(len(range(0, len(info.valid_steps), step)) for info in dcd_infos)
    if total_frames < 1:
        print("    fast: ERROR no valid frames to analyse")
        return False

    equil_start = total_frames // 10
    target_chunks = max(workers * 2, len(dcd_infos))
    chunk_size = max(1, math.ceil(total_frames / target_chunks))

    tasks: list[dict] = []
    global_pos = 0
    for info in dcd_infos:
        if info.natom != topo.natom:
            print(
                f"    fast: ERROR {info.path.name} has {info.natom} atoms, "
                f"PSF has {topo.natom}"
            )
            return False
        indices = list(range(0, len(info.valid_steps), step))
        for start in range(0, len(indices), chunk_size):
            sub_idx = indices[start : start + chunk_size]
            sub_steps = [info.valid_steps[i] for i in sub_idx]
            sub_gpos = list(range(global_pos, global_pos + len(sub_idx)))
            global_pos += len(sub_idx)
            tasks.append(
                {
                    "dcd": info.path,
                    "data_offset": info.data_offset,
                    "frame_bytes": info.frame_bytes,
                    "natom": info.natom,
                    "frame_indices": sub_idx,
                    "frame_steps": sub_steps,
                    "global_frame_pos": sub_gpos,
                    "equil_start": equil_start,
                    "active_pairs": active_pairs,
                    "topo": topo,
                    "ow_hw_step": ow_hw_step,
                    "hbonds_pbc": hbonds_pbc,
                    "compute_extra": compute_extra,
                }
            )

    print(
        f"    fast: {total_frames} frames across {len(dcd_infos)} DCD(s) "
        f"(stride {step}"
        + (f", Ow_Hw stride {ow_hw_step}" if ow_hw_step > 1 else "")
        + f", {workers} worker{'s' if workers != 1 else ''}, "
        + ("H-bonds PBC" if hbonds_pbc else "H-bonds VMD-exact")
        + (", +extra" if compute_extra else "")
        + ")"
    )

    if workers <= 1 or len(tasks) == 1:
        results = [_process_chunk(t) for t in tasks]
    else:
        # scipy.spatial.cKDTree and NumPy release the GIL, so threads avoid
        # Windows process-spawn overhead and OpenBLAS per-process RAM blowup.
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(_process_chunk, tasks))

    # Aggregate g(r) & N(r)
    edges = np.arange(GOFR_NBINS + 1, dtype=np.float64) * GOFR_DELTA
    r_centers = (np.arange(GOFR_NBINS, dtype=np.float64) + 0.5) * GOFR_DELTA
    shell_vol = (4.0 / 3.0) * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)

    for pname, s1, s2 in active_pairs:
        n1 = len(topo.selections[s1])
        n2 = len(topo.selections[s2])
        tot_cnt = sum(r["hist_counts"][pname] for r in results)
        tot_vol = sum(r["hist_vol"][pname] for r in results)
        nfr = sum(r["pair_nframes"][pname] for r in results)

        norm_pairs = n1 * (n1 - 1) if s1 == s2 else n1 * n2
        g = tot_vol / (nfr * norm_pairs * shell_vol)
        n_cum = np.cumsum(tot_cnt) / (nfr * n1)

        if pname in INTRA:
            rcut, nintra = INTRA[pname]
            mask = r_centers < rcut
            g = np.where(mask, 0.0, g)
            n_cum = np.where(mask, 0.0, n_cum - nintra)

        write_columns(out / "G(r)" / f"{pname}.dat", r_centers, g)
        write_columns(out / "N(r)" / f"{pname}.dat", r_centers, n_cum)

    # Write H-bonds (already ordered by frame)
    hb_all: list[tuple[int, int]] = []
    for r in results:
        hb_all.extend(r["hb_results"])

    nwater = len(topo.water_o)
    (out / "Hydrogen_bonds.dat").write_text(
        "".join(f"{ts} {cnt}\n" for ts, cnt in hb_all)
    )
    if nwater > 0:
        (out / "Hydrogen_bonds_per_water.dat").write_text(
            "".join(f"{ts} {2.0 * cnt / nwater:.4f}\n" for ts, cnt in hb_all)
        )

    # Write extra membrane observables into Extra/
    if compute_extra and len(topo.dmpc_p) > 0:
        extra_dir = out / "Extra"
        extra_dir.mkdir(exist_ok=True)

        # 1. Bilayer thickness D_HH(t)
        thick_all: list[tuple[int, float]] = []
        for r in results:
            thick_all.extend(r["thick_results"])
        (extra_dir / "Bilayer_thickness.dat").write_text(
            "# TS  D_PP_Angstrom\n"
            + "".join(f"{ts} {d:.4f}\n" for ts, d in thick_all)
        )

        # 2. Acyl chain deuterium order parameters |S_CD|
        n_eq = sum(r["equil_nframes"] for r in results)
        if n_eq > 0:
            sn1_c2 = sum(r["sn1_cos2"] for r in results) / n_eq
            sn2_c2 = sum(r["sn2_cos2"] for r in results) / n_eq
            scd1 = np.abs(0.5 * (3.0 * sn1_c2 - 1.0))
            scd2 = np.abs(0.5 * (3.0 * sn2_c2 - 1.0))
            scd_m = 0.5 * (scd1 + scd2)
            (extra_dir / "Order_parameter.dat").write_text(
                "# carbon  SCD_sn1  SCD_sn2  SCD_mean\n"
                + "".join(
                    f"{k} {s1:.5f} {s2:.5f} {sm:.5f}\n"
                    for k, s1, s2, sm in zip(range(2, 15), scd1, scd2, scd_m)
                )
            )

            # 3. Number density profiles rho(z) in nm^-3
            z_centers = -Z_DENS_HALF + (np.arange(Z_DENS_NBINS) + 0.5) * Z_DENS_DELTA
            species = ("water", "tails", "P", "N", "Na", "Cl", "CHL1_O3")
            dens = {sp: sum(r["dens_accum"][sp] for r in results) / n_eq for sp in species}
            (extra_dir / "Density_profiles.dat").write_text(
                "# z_A  water  DMPC_tails  DMPC_P  DMPC_N  Na  Cl  CHL1_O3\n"
                + "".join(
                    f"{z:.2f} "
                    + " ".join(f"{dens[sp][i]:.5f}" for sp in species)
                    + "\n"
                    for i, z in enumerate(z_centers)
                )
            )

            # 4. P->N headgroup dipole tilt angle distribution
            pn_hist = sum(r["pn_hist"] for r in results)
            pn_cnt = sum(r["pn_cnt"] for r in results)
            pn_mean = sum(r["pn_sum"] for r in results) / max(pn_cnt, 1)
            pn_prob = pn_hist / max(pn_cnt * PN_ANGLE_DELTA, 1.0)
            ang_centers = (np.arange(PN_ANGLE_NBINS) + 0.5) * PN_ANGLE_DELTA
            (extra_dir / "PN_tilt_angle.dat").write_text(
                f"# angle_deg  prob_density  (mean_deg={pn_mean:.3f})\n"
                + "".join(f"{a:.1f} {p:.6f}\n" for a, p in zip(ang_centers, pn_prob))
            )

        # 5. 2D Lateral MSD (COM-corrected)
        dmpc_xy = np.concatenate([r["dmpc_xy"] for r in results if r["dmpc_xy"] is not None], axis=0)
        chl_chunks = [r["chl_xy"] for r in results if r["chl_xy"] is not None]
        chl_xy = np.concatenate(chl_chunks, axis=0) if chl_chunks else None
        box_xy = np.concatenate([r["box_xy"] for r in results if r["box_xy"] is not None], axis=0)
        steps_all = [ts for ts, _ in thick_all]
        lag_ns, msd_dmpc, msd_chl = _compute_lateral_msd(dmpc_xy, chl_xy, box_xy, steps_all)
        (extra_dir / "Lateral_MSD.dat").write_text(
            "# lag_ns  MSD_DMPC_A2  MSD_CHL1_A2\n"
            + "".join(
                f"{t:.4f} {md:.4f} {mc:.4f}\n"
                for t, md, mc in zip(lag_ns, msd_dmpc, msd_chl)
            )
        )

    dt = time.time() - t0
    print(
        f"    fast: {len(active_pairs)} g(r)/N(r) pairs + H-bonds ({nwater} waters)"
        + (" + 5 extra observables" if compute_extra and len(topo.dmpc_p) > 0 else "")
        + f" finished in {dt:.1f} s ({total_frames / max(dt, 1e-6):.1f} frames/s)"
    )
    return True


# --------------------------------------------------------------------------
# Verification against existing VMD reference outputs
# --------------------------------------------------------------------------
def compare_tables(new_path: Path, ref_path: Path) -> tuple[float, float, int]:
    """Return (max_abs_diff, max_rel_diff, n_rows) between two numeric .dat files."""
    a = np.loadtxt(new_path)
    b = np.loadtxt(ref_path)
    if a.shape != b.shape:
        raise ValueError(f"shape mismatch: new {a.shape} vs ref {b.shape}")
    diff = np.abs(a - b)
    max_abs = float(np.max(diff))
    denom = np.maximum(np.abs(b), 1e-9)
    max_rel = float(np.max(diff / denom))
    return max_abs, max_rel, a.shape[0]


def verify_section(
    name: str,
    run: Path,
    ref_dir: Path,
    step: int,
    ow_hw_step: int,
    hbonds_pbc: bool,
    workers: int,
    base_only: bool,
    max_parts: int | None,
) -> bool:
    """Run fast analysis into a temp directory and compare every file against ref_dir."""
    if not ref_dir.is_dir() or not (ref_dir / "Hydrogen_bonds.dat").is_file():
        print(f"    verify: skipped (no reference VMD outputs in {ref_dir})")
        return True

    # Auto-match the number of parts in the reference unless explicitly overridden
    ref_hb = np.loadtxt(ref_dir / "Hydrogen_bonds.dat")
    ref_last_ts = int(ref_hb[-1, 0]) if ref_hb.ndim == 2 else int(ref_hb[0])
    parts = production_parts(run, base_only=base_only, max_parts=max_parts)
    dcd_infos = [scan_dcd(dcd) for dcd, _ in parts]

    if max_parts is None and not base_only:
        matched_parts = []
        matched_infos = []
        for (dcd, log), info in zip(parts, dcd_infos):
            if info.valid_steps and info.valid_steps[0] <= ref_last_ts:
                matched_parts.append((dcd, log))
                matched_infos.append(info)
            if info.valid_steps and info.valid_steps[-1] >= ref_last_ts:
                break
        if matched_parts and len(matched_parts) != len(parts):
            print(
                f"    verify: matching reference length ({len(ref_hb)} frames, "
                f"up to TS={ref_last_ts} -> {len(matched_parts)} of {len(parts)} parts)"
            )
            parts = matched_parts
            dcd_infos = matched_infos

    with tempfile.TemporaryDirectory(prefix=f"verify_{name}_") as tmp:
        tmp_dir = Path(tmp)
        write_log_data([log for _, log in parts], tmp_dir)
        write_area_per_lipid(run, tmp_dir, dcd_infos)
        ok = run_trajectory_analysis(
            run, tmp_dir, dcd_infos, step, ow_hw_step, hbonds_pbc, workers,
            compute_extra=False,
        )
        if not ok:
            return False

        # Tolerances:
        # - Logs & area: exact (1e-6 / 1e-4)
        # - H-bonds (VMD-exact mode): <= 1 bond out of thousands (float32 vs float64
        #   cutoff boundary tie in VMD's C++ float32 distance/angle check)
        # - g(r) / N(r): tiny float32/float64 bin-edge rounding (< 5e-3 for sparse ion g(r), < 5e-4 for N(r))
        tolerances = {
            "Energy.dat": 1e-6,
            "Temperature.dat": 1e-6,
            "PresVSPressAvg.dat": 1e-6,
            "Area_per_lipid.dat": 1e-4,
            "Hydrogen_bonds.dat": 1.0 if not hbonds_pbc else 1e9,
            "Hydrogen_bonds_per_water.dat": 5e-4 if not hbonds_pbc else 1e9,
        }

        all_ok = True
        print(f"    verify against {ref_dir.relative_to(PROJECT_DIR)}:")
        for fname, tol in tolerances.items():
            ref_p = ref_dir / fname
            new_p = tmp_dir / fname
            if not ref_p.is_file():
                continue
            try:
                mabs, mrel, nrows = compare_tables(new_p, ref_p)
            except Exception as exc:
                print(f"      FAIL {fname:30s}: {exc}")
                all_ok = False
                continue
            passed = mabs <= tol
            if not passed:
                all_ok = False
            tag = "OK  " if passed else "FAIL"
            print(f"      {tag} {fname:30s} ({nrows:4d} rows)  max_abs={mabs:.3e}")

        for sub, tol in (("G(r)", 5e-3), ("N(r)", 5e-4)):
            ref_sub = ref_dir / sub
            if not ref_sub.is_dir():
                continue
            for ref_p in sorted(ref_sub.glob("*.dat")):
                new_p = tmp_dir / sub / ref_p.name
                rel_name = f"{sub}/{ref_p.name}"
                if not new_p.is_file():
                    print(f"      FAIL {rel_name:30s}: missing in new output")
                    all_ok = False
                    continue
                try:
                    mabs, mrel, nrows = compare_tables(new_p, ref_p)
                except Exception as exc:
                    print(f"      FAIL {rel_name:30s}: {exc}")
                    all_ok = False
                    continue
                passed = mabs <= tol
                if not passed:
                    all_ok = False
                tag = "OK  " if passed else "FAIL"
                print(
                    f"      {tag} {rel_name:30s} ({nrows:4d} bins)  "
                    f"max_abs={mabs:.3e}  max_rel={mrel:.3e}"
                )
        return all_ok


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument(
        "--run", action="append", default=[], metavar="NAME=PATH",
        help="extra run: section name and NAMD folder (repeatable)",
    )
    ap.add_argument("--only", nargs="+", metavar="NAME", help="only these sections")
    ap.add_argument(
        "--skip-traj", action="store_true",
        help="only NAMD log data and area per lipid (skip g(r), N(r), H-bonds)",
    )
    ap.add_argument(
        "--no-report", action="store_true",
        help="do not run make_plots.py at the end",
    )
    ap.add_argument(
        "--step", type=int, default=1,
        help="use every N-th trajectory frame (default 1 = all)",
    )
    ap.add_argument(
        "--ow-hw-step", type=int, default=1,
        help="extra stride for Ow_Hw g(r) only (default 1 = all frames; e.g. 10 for extra speed)",
    )
    ap.add_argument(
        "--hbonds-pbc", action="store_true",
        help="apply periodic boundary conditions to water H-bonds (default: match VMD no-PBC)",
    )
    ap.add_argument(
        "--workers", type=int, default=max(1, os.cpu_count() or 4),
        help="number of parallel worker processes (default: all CPU cores)",
    )
    ap.add_argument(
        "--base-only", action="store_true",
        help="only the first production (step7_production), ignore extensions",
    )
    ap.add_argument(
        "--max-parts", type=int, default=None,
        help="analyse at most the first N production parts",
    )
    ap.add_argument(
        "--verify", action="store_true",
        help="verify outputs in a temporary folder against existing Plots/<Section>/ files (writes nothing)",
    )
    args = ap.parse_args(argv)

    runs = dict(RUNS)
    for item in args.run:
        name, sep, path = item.partition("=")
        if not sep or not name or not path:
            ap.error(f"--run expects NAME=PATH, got {item!r}")
        runs[name] = path
    if args.only:
        unknown = [n for n in args.only if n not in runs]
        if unknown:
            ap.error("unknown section(s): " + ", ".join(unknown) + ". Known: " + ", ".join(runs))
        runs = {n: runs[n] for n in args.only}

    t_total = time.time()
    done, failed, skipped = [], [], []

    for name, pattern in runs.items():
        run = resolve_run(pattern)
        rel = (
            run.relative_to(PROJECT_DIR)
            if run and run.is_relative_to(PROJECT_DIR)
            else (run or pattern)
        )
        print(f"[{name}] {rel}")
        ok, why = check_run(run)
        if not ok:
            print(f"    skipped: {why}")
            skipped.append(name)
            continue

        if args.verify:
            passed = verify_section(
                name=name,
                run=run,
                ref_dir=PLOTS_DIR / name,
                step=args.step,
                ow_hw_step=args.ow_hw_step,
                hbonds_pbc=args.hbonds_pbc,
                workers=args.workers,
                base_only=args.base_only,
                max_parts=args.max_parts,
            )
            (done if passed else failed).append(name)
            continue

        out = PLOTS_DIR / name
        out.mkdir(exist_ok=True)
        parts = production_parts(run, base_only=args.base_only, max_parts=args.max_parts)
        print(
            f"    production: {len(parts)} part(s)"
            + ("" if len(parts) == 1 else " (" + ", ".join(d.stem for d, _ in parts) + ")")
            + (" [--base-only]" if args.base_only else "")
        )
        try:
            write_log_data([log for _, log in parts], out)
            dcd_infos = [scan_dcd(dcd) for dcd, _ in parts]
            for info in dcd_infos:
                if not info.valid_steps:
                    raise ValueError(f"{info.path.name} has no valid frames")
                if len(info.valid_steps) < info.nset_header:
                    print(
                        f"    WARNING {info.path.name}: only {len(info.valid_steps)} of "
                        f"{info.nset_header} frames are valid (empty after step "
                        f"{info.valid_steps[-1]}). Analysing valid frames only."
                    )
            write_area_per_lipid(run, out, dcd_infos)
        except (ValueError, OSError, IndexError, struct.error) as exc:
            print(f"    ERROR reading log/box: {str(exc)[:200]}")
            failed.append(name)
            continue

        if not args.skip_traj:
            if not run_trajectory_analysis(
                run=run,
                out=out,
                dcd_infos=dcd_infos,
                step=args.step,
                ow_hw_step=args.ow_hw_step,
                hbonds_pbc=args.hbonds_pbc,
                workers=args.workers,
            ):
                failed.append(name)
                continue
        done.append(name)

    print()
    label = "Verified" if args.verify else "Analysed"
    print(f"{label}: {', '.join(done) or '-'}  (total {time.time() - t_total:.1f} s)")
    if skipped:
        print(f"Skipped:  {', '.join(skipped)}")
    if failed:
        print(f"FAILED:   {', '.join(failed)}")

    if not args.verify and not args.no_report and done:
        print("\nBuilding reports ...")
        sys.path.insert(0, str(PLOTS_DIR))
        if (PLOTS_DIR / "make_comparison_report.py").is_file():
            import make_comparison_report
            make_comparison_report.main([])
        import make_plots
        make_plots.main([])
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
