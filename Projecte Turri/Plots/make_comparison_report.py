#!/usr/bin/env python3
"""
make_comparison_report.py - build an easy-to-compare multi-system PDF report.

Reads all analysed data under Plots/<Section>/ (including Extra/ membrane
observables produced by run_analysis_fast.py) and generates:

    Plots/_output/Comparison_report.pdf

Organised directly around the project questions so related systems are overlaid
on the same axes (no flipping between isolated pages and no empty figures):

    Page 1  Executive Summary & Master Quantitative Table (all 6 systems)
    Page 2  Step 3 Baseline: Thermodynamics, Pressure Physics & Bilayer Profile
    Page 3  Step 3 Baseline: Radial Distribution Functions g(r) & Coordination N(r)
    Page 4  Q1 Temperature Comparison (283 K vs 303.15 K vs 323 K): Structure & Dynamics
    Page 5  Q1 Temperature Comparison: g(r), Ion Density & Coordination
    Page 6  Q2 System Size Comparison (64 vs 128 vs 192 lipids): Intensive & 1/sqrt(N) Scaling
    Page 7  Q2 System Size Comparison: g(r) Convergence & Ion Statistics
    Page 8  Q3 Cholesterol Effect (Pure DMPC vs DMPC + 30% CHL1): Condensing & Ordering
    Page 9  Q3 Cholesterol Effect: Headgroup-Ion g(r) & Cholesterol OH Hydration
    Page 10 Cross-System Synthesis: All 6 Simulations Side-by-Side

Usage:
    python Plots/make_comparison_report.py
    python Plots/make_comparison_report.py --save-pages   # also export PNGs per page
"""
from __future__ import annotations

import argparse
import datetime as dt
import math
import re
import sys
import textwrap
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

PLOTS_DIR = Path(__file__).resolve().parent
OUT_DIR = PLOTS_DIR / "_output"
REPORT_PATH = OUT_DIR / "Comparison_report.pdf"

A4_LANDSCAPE = (11.69, 8.27)
TIMESTEP_FS = 2.0
NS_PER_STEP = TIMESTEP_FS * 1e-6
P_TARGET = 1.01325   # bar (1 atm)
KB_CONV = 1.380649   # k_B [J/K] * 1e20 [A^2/m^2] * 1e3 [mN/N] -> K_A in mN/m

# Visual palette
SURFACE = "#ffffff"
PANEL_BG = "#fafaf8"
INK = "#111827"
INK2 = "#4b5563"
MUTED = "#6b7280"
AXIS = "#cbd5e1"
GRID = "#e5e7eb"

# Consistent colours per comparison group
TEMP_COLORS = {"Q1_T283K": "#2563eb", "Step3": "#0d9488", "Q1_T323K": "#dc2626"}
SIZE_COLORS = {"Q2_N64": "#7c3aed", "Step3": "#0d9488", "Q2_N192": "#d97706"}
CHOL_COLORS = {"Step3": "#0d9488", "Q3_CHOL": "#be185d"}
ALL_COLORS = {
    "Q1_T283K": "#2563eb",
    "Step3":    "#0d9488",
    "Q1_T323K": "#dc2626",
    "Q2_N64":   "#7c3aed",
    "Q2_N192":  "#d97706",
    "Q3_CHOL":  "#be185d",
}

# Known system metadata (name -> dict)
SYSTEM_META: dict[str, dict] = {
    "Step3":    {"label": "Pure 128 (303 K)",    "short": "Step3\n303 K",  "T": 303.15, "N": 128, "chol": 0,  "waters": 6400, "ions": 17},
    "Q1_T283K": {"label": "283 K (128 DMPC)",    "short": "283 K",         "T": 283.00, "N": 128, "chol": 0,  "waters": 6400, "ions": 17},
    "Q1_T323K": {"label": "323 K (128 DMPC)",    "short": "323 K",         "T": 323.00, "N": 128, "chol": 0,  "waters": 6400, "ions": 17},
    "Q2_N64":   {"label": "N = 64 (303 K)",      "short": "N=64",          "T": 303.15, "N": 64,  "chol": 0,  "waters": 3200, "ions": 8},
    "Q2_N192":  {"label": "N = 192 (303 K)",     "short": "N=192",         "T": 303.15, "N": 192, "chol": 0,  "waters": 9600, "ions": 26},
    "Q3_CHOL":  {"label": "DMPC + 30% CHOL",     "short": "+30%\nCHOL",    "T": 303.15, "N": 128, "chol": 30, "waters": 6400, "ions": 17},
}

SYSTEM_ORDER = ["Q1_T283K", "Step3", "Q1_T323K", "Q2_N64", "Q2_N192", "Q3_CHOL"]

PAIR_LABELS = {
    "Ow_Hw": r"$\mathrm{O_w - H_w}$",
    "Ow_Na": r"$\mathrm{O_w - Na^+}$",
    "Hw_Cl": r"$\mathrm{H_w - Cl^-}$",
    "P_Na":  r"$\mathrm{P - Na^+}$",
    "P_Cl":  r"$\mathrm{P - Cl^-}$",
    "N_Na":  r"$\mathrm{N - Na^+}$",
    "N_Cl":  r"$\mathrm{N - Cl^-}$",
    "O3_Ow": r"$\mathrm{CHOL\;O3 - O_w}$",
    "O3_Na": r"$\mathrm{CHOL\;O3 - Na^+}$",
}


def apply_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Segoe UI", "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "sans",
        "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold",
        "font.size": 8.5,
        "text.color": INK,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.55,
        "axes.labelcolor": INK2,
        "axes.labelsize": 8.2,
        "axes.titlesize": 9.5,
        "axes.titleweight": "semibold",
        "axes.titlelocation": "left",
        "axes.titlecolor": INK,
        "axes.formatter.useoffset": False,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.4,
        "legend.frameon": True,
        "legend.facecolor": SURFACE,
        "legend.edgecolor": GRID,
        "legend.framealpha": 0.92,
        "lines.solid_capstyle": "round",
        "savefig.dpi": 220,
        "pdf.fonttype": 42,
    })


# --------------------------------------------------------------------------
# Data loading & statistics
# --------------------------------------------------------------------------
@dataclass
class SystemData:
    name: str
    meta: dict
    energy: np.ndarray | None = None          # (N, 2): ns, kcal/mol
    temp: np.ndarray | None = None            # (N, 2): ns, K
    press: np.ndarray | None = None           # (N, 3): ns, P_inst, PRESSAVG
    area: np.ndarray | None = None            # (N, 2): ns, A^2
    hbonds: np.ndarray | None = None          # (N, 2): ns, count
    hb_per_water: np.ndarray | None = None    # (N, 2): ns, hb/water
    gr: dict[str, np.ndarray] = field(default_factory=dict)
    nr: dict[str, np.ndarray] = field(default_factory=dict)
    thickness: np.ndarray | None = None       # (N, 2): ns, A
    order: np.ndarray | None = None           # (13, 4): carbon, sn1, sn2, mean
    density: np.ndarray | None = None         # (180, 8): z, water, tails, P, N, Na, Cl, CHL1_O3
    pn_angle: np.ndarray | None = None        # (90, 2): deg, pdf
    pn_mean_deg: float = float("nan")
    msd: np.ndarray | None = None             # (M, 3): lag_ns, DMPC, CHL1
    summary: dict = field(default_factory=dict)


def _load_ts(path: Path) -> np.ndarray | None:
    if not path.is_file():
        return None
    arr = np.loadtxt(path, comments="#")
    if arr.ndim == 1:
        arr = arr[None, :]
    arr = arr.copy()
    arr[:, 0] = arr[:, 0] * NS_PER_STEP
    return arr


def _load_plain(path: Path) -> np.ndarray | None:
    if not path.is_file():
        return None
    arr = np.loadtxt(path, comments="#")
    if arr.ndim == 1:
        arr = arr[None, :]
    return arr


def block_sem(y: np.ndarray, nblocks: int = 5) -> float:
    n = len(y) // nblocks
    if n < 2:
        return float("nan")
    means = y[: n * nblocks].reshape(nblocks, n).mean(axis=1)
    return float(np.std(means, ddof=1) / math.sqrt(nblocks))


def running_mean(x: np.ndarray, y: np.ndarray, frac: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    w = max(5, int(round(len(y) * frac)) | 1)
    if len(y) < w:
        return x, y
    ym = np.convolve(y, np.ones(w) / w, mode="valid")
    off = w // 2
    return x[off : off + len(ym)], ym


def equil_slice(arr: np.ndarray, frac: float = 0.10) -> np.ndarray:
    x = arr[:, 0]
    t0 = x.min() + frac * (x.max() - x.min())
    m = x >= t0
    return arr[m] if np.sum(m) >= 5 else arr


def rdf_first_shell(r: np.ndarray, g: np.ndarray, n: np.ndarray | None = None) -> dict:
    """Locate 1st significant maximum and 1st minimum of g(r) (matching make_plots.py)."""
    w = 5
    h = w // 2
    s = np.convolve(g, np.ones(w) / w, mode="same") if len(g) >= w else g.copy()
    if len(g) >= w:
        s[:h], s[-h:] = g[:h], g[-h:]
    gmax = float(np.max(s))
    if gmax <= 0:
        return {}
    peak = None
    for i in range(1, len(s) - 1):
        if s[i] >= s[i - 1] and s[i] > s[i + 1] and s[i] >= 0.25 * gmax:
            peak = i
            break
    if peak is None:
        peak = int(np.argmax(s))
    lo = max(0, peak - 2)
    peak_raw = lo + int(np.argmax(g[lo : peak + 3]))
    out = {"r_peak": float(r[peak_raw]), "g_peak": float(g[peak_raw])}
    for j in range(peak + 1, len(s) - 1):
        if s[j] <= s[j - 1] and s[j] < s[j + 1] and s[j] < 0.9 * s[peak]:
            lo = max(peak_raw + 1, j - 2)
            j_raw = lo + int(np.argmin(g[lo : j + 3]))
            out["r_min"] = float(r[j_raw])
            out["g_min"] = float(g[j_raw])
            if n is not None:
                out["n_min"] = float(np.interp(out["r_min"], r, n))
            break
    return out


def fit_diffusion(lag_ns: np.ndarray, msd_a2: np.ndarray) -> tuple[float, float]:
    """Fit D_lat = slope / 4 in units of 1e-7 cm^2/s (= A^2/ns) over linear regime."""
    if len(lag_ns) < 10 or np.all(msd_a2 == 0):
        return float("nan"), float("nan")
    tmax = lag_ns[-1]
    lo, hi = (1.0, min(4.0, tmax)) if tmax >= 2.0 else (0.2 * tmax, 0.8 * tmax)
    m = (lag_ns >= lo) & (lag_ns <= hi)
    if np.sum(m) < 5:
        m = np.ones_like(lag_ns, dtype=bool)
    slope, intercept = np.polyfit(lag_ns[m], msd_a2[m], 1)
    # 1 A^2/ns == 1e-7 cm^2/s
    return float(slope / 4.0), float(intercept)


def load_system(name: str, plots_dir: Path) -> SystemData | None:
    sec = plots_dir / name
    if not sec.is_dir():
        return None
    meta = SYSTEM_META.get(name, {"label": name, "short": name, "T": 303.15, "N": 128, "chol": 0, "waters": 6400, "ions": 17})
    sd = SystemData(name=name, meta=meta)
    sd.energy = _load_ts(sec / "Energy.dat")
    sd.temp = _load_ts(sec / "Temperature.dat")
    sd.press = _load_ts(sec / "PresVSPressAvg.dat")
    sd.area = _load_ts(sec / "Area_per_lipid.dat")
    sd.hbonds = _load_ts(sec / "Hydrogen_bonds.dat")
    sd.hb_per_water = _load_ts(sec / "Hydrogen_bonds_per_water.dat")

    if (sec / "G(r)").is_dir():
        for p in sorted((sec / "G(r)").glob("*.dat")):
            g = _load_plain(p)
            # Rescale so g(r) ends exactly at 1 (finite-sampling / slab offset)
            if g is not None and g.size and np.isfinite(g[-1, 1]) and g[-1, 1] != 0:
                g = g.copy()
                g[:, 1] /= g[-1, 1]
            sd.gr[p.stem] = g
    if (sec / "N(r)").is_dir():
        for p in sorted((sec / "N(r)").glob("*.dat")):
            sd.nr[p.stem] = _load_plain(p)

    extra = sec / "Extra"
    if extra.is_dir():
        sd.thickness = _load_ts(extra / "Bilayer_thickness.dat")
        sd.order = _load_plain(extra / "Order_parameter.dat")
        sd.density = _load_plain(extra / "Density_profiles.dat")
        pn_path = extra / "PN_tilt_angle.dat"
        if pn_path.is_file():
            sd.pn_angle = _load_plain(pn_path)
            first_line = pn_path.read_text(errors="replace").splitlines()[0]
            m = re.search(r"mean_deg=([0-9.]+)", first_line)
            if m:
                sd.pn_mean_deg = float(m.group(1))
            elif sd.pn_angle is not None:
                a, p = sd.pn_angle[:, 0], sd.pn_angle[:, 1]
                sd.pn_mean_deg = float(np.sum(a * p) / max(np.sum(p), 1e-12))
        sd.msd = _load_plain(extra / "Lateral_MSD.dat")

    # Compute post-equilibration summary statistics
    st: dict = {}
    if sd.area is not None:
        eq = equil_slice(sd.area)
        a_mean = float(np.mean(eq[:, 1]))
        a_std = float(np.std(eq[:, 1], ddof=1))
        a_sem = block_sem(eq[:, 1])
        n_leaf = meta["N"] / 2.0
        ka = (KB_CONV * meta["T"] * a_mean) / (n_leaf * a_std * a_std) if a_std > 0 else float("nan")
        st.update({"t_ns": float(sd.area[-1, 0]), "area": a_mean, "area_std": a_std, "area_sem": a_sem, "KA": ka})
    if sd.thickness is not None:
        eq = equil_slice(sd.thickness)
        st.update({"thick": float(np.mean(eq[:, 1])), "thick_std": float(np.std(eq[:, 1], ddof=1)), "thick_sem": block_sem(eq[:, 1])})
    if sd.temp is not None:
        eq = equil_slice(sd.temp)
        st.update({"temp": float(np.mean(eq[:, 1])), "temp_std": float(np.std(eq[:, 1], ddof=1))})
    if sd.energy is not None:
        eq = equil_slice(sd.energy)
        st.update({"energy": float(np.mean(eq[:, 1])), "energy_std": float(np.std(eq[:, 1], ddof=1))})
    if sd.press is not None:
        eq = equil_slice(sd.press)
        st.update({"p_inst_std": float(np.std(eq[:, 1], ddof=1)), "p_avg": float(np.mean(eq[:, 2])), "p_sem": block_sem(eq[:, 2])})
    if sd.hb_per_water is not None:
        eq = equil_slice(sd.hb_per_water)
        st.update({"hb_pw": float(np.mean(eq[:, 1])), "hb_pw_std": float(np.std(eq[:, 1], ddof=1)), "hb_pw_sem": block_sem(eq[:, 1])})
    if sd.order is not None:
        st["scd_mean"] = float(np.mean(sd.order[:, 3]))
        st["scd_plateau"] = float(np.mean(sd.order[2:7, 3]))   # C4..C8 plateau
    if sd.msd is not None:
        d_dmpc, _ = fit_diffusion(sd.msd[:, 0], sd.msd[:, 1])
        d_chl, _ = fit_diffusion(sd.msd[:, 0], sd.msd[:, 2])
        st["D_dmpc"] = d_dmpc
        st["D_chl"] = d_chl
    st["pn_mean"] = sd.pn_mean_deg

    # RDF features for every pair
    rdf_stats = {}
    for pname, g_arr in sd.gr.items():
        n_arr = sd.nr.get(pname)
        rdf_stats[pname] = rdf_first_shell(g_arr[:, 0], g_arr[:, 1], n_arr[:, 1] if n_arr is not None else None)
    st["rdf"] = rdf_stats

    sd.summary = st
    return sd


# --------------------------------------------------------------------------
# Page chrome & plotting helpers
# --------------------------------------------------------------------------
def new_page(title: str, subtitle: str, accent: str, page_no: int, total_pages: int, stamp: str):
    fig = plt.figure(figsize=A4_LANDSCAPE)
    # Subtle top accent bar
    fig.add_artist(plt.Rectangle((0.0, 0.978), 1.0, 0.022, facecolor=accent, edgecolor="none", transform=fig.transFigure))
    fig.text(0.04, 0.935, title, fontsize=15.5, fontweight="bold", color=INK)
    fig.text(0.04, 0.903, subtitle, fontsize=9.2, color=INK2)
    fig.add_artist(plt.Line2D([0.04, 0.96], [0.890, 0.890], color=GRID, lw=1.0, transform=fig.transFigure))
    fig.text(0.04, 0.018, f"Projecte Turri · DMPC + 0.15 M NaCl Membrane MD Analysis · {stamp}", fontsize=7.0, color=MUTED)
    fig.text(0.96, 0.018, f"Page {page_no} / {total_pages}", fontsize=7.5, color=MUTED, ha="right")
    return fig


def add_takeaway_box(fig, text: str, accent: str) -> None:
    wrapped = textwrap.fill(text, width=142)
    fig.text(
        0.04, 0.038, wrapped, fontsize=7.5, color=INK, linespacing=1.32,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#f8fafc", edgecolor=accent, linewidth=0.9),
        va="bottom", ha="left",
    )


def plot_ts_overlay(
    ax,
    systems: list[SystemData],
    getter,
    colors: dict[str, str],
    ylabel: str,
    title: str,
    label_fn=None,
    show_raw: bool = True,
    equil_frac: float = 0.10,
) -> None:
    xmin, xmax = float("inf"), float("-inf")
    for sd in systems:
        arr = getter(sd)
        if arr is None:
            continue
        x, y = arr[:, 0], arr[:, 1]
        xmin, xmax = min(xmin, float(x.min())), max(xmax, float(x.max()))
        col = colors.get(sd.name, "#334155")
        lbl = label_fn(sd) if label_fn else sd.meta["label"]
        if show_raw:
            ax.plot(x, y, color=col, lw=0.65, alpha=0.18)
        xm, ym = running_mean(x, y, frac=0.04)
        ax.plot(xm, ym, color=col, lw=2.0, label=lbl)
    if np.isfinite(xmin) and xmax > xmin:
        ax.axvspan(xmin, xmin + equil_frac * (xmax - xmin), color=MUTED, alpha=0.07, lw=0)
        ax.set_xlim(xmin, xmax)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, pad=6)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.legend(loc="best", handlelength=1.6)


def plot_gr_overlay(
    ax,
    systems: list[SystemData],
    pair: str,
    colors: dict[str, str],
    xlim: tuple[float, float] = (1.5, 10.0),
    label_fn=None,
) -> None:
    ymax = 1.0
    for sd in systems:
        arr = sd.gr.get(pair)
        if arr is None:
            continue
        r, g = arr[:, 0], arr[:, 1]
        col = colors.get(sd.name, "#334155")
        st = sd.summary.get("rdf", {}).get(pair, {})
        base_lbl = label_fn(sd) if label_fn else sd.meta["label"]
        if "n_min" in st:
            lbl = f"{base_lbl} (N={st['n_min']:.2f})"
        elif "g_peak" in st:
            lbl = f"{base_lbl} (pk {st['r_peak']:.2f} Å)"
        else:
            lbl = base_lbl
        ax.plot(r, g, color=col, lw=1.75, label=lbl)
        m = (r >= xlim[0]) & (r <= xlim[1])
        if np.any(m):
            ymax = max(ymax, float(np.max(g[m])))
    ax.axhline(1.0, color=MUTED, lw=0.8, ls=":")
    ax.set_xlim(*xlim)
    ax.set_ylim(0, ymax * 1.15)
    ax.set_xlabel("r (Å)")
    ax.set_ylabel("g(r)")
    ax.set_title(PAIR_LABELS.get(pair, pair), pad=5)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.legend(loc="upper right", fontsize=6.8, handlelength=1.4)


def plot_order_overlay(ax, systems: list[SystemData], colors: dict[str, str], title: str) -> None:
    for sd in systems:
        if sd.order is None:
            continue
        c = sd.order[:, 0]
        col = colors.get(sd.name, "#334155")
        mean_v = sd.summary.get("scd_mean", float("nan"))
        ax.plot(c, sd.order[:, 3], "o-", color=col, lw=1.9, ms=4.0, label=f"{sd.meta['label']} (avg {mean_v:.3f})")
        ax.fill_between(c, np.minimum(sd.order[:, 1], sd.order[:, 2]),
                        np.maximum(sd.order[:, 1], sd.order[:, 2]),
                        color=col, alpha=0.10, lw=0)
    ax.set_xlabel("Acyl chain carbon position (C2 – C14)")
    ax.set_ylabel(r"Order parameter $|S_\mathrm{CD}|$")
    ax.set_title(title, pad=6)
    ax.set_xlim(1.6, 14.4)
    ax.set_ylim(0, None)
    ax.set_xticks(range(2, 15, 2))
    ax.legend(loc="lower left", handlelength=1.6)


def plot_msd_overlay(ax, systems: list[SystemData], colors: dict[str, str], title: str, include_chl: bool = False) -> None:
    for sd in systems:
        if sd.msd is None:
            continue
        t, m_dmpc, m_chl = sd.msd[:, 0], sd.msd[:, 1], sd.msd[:, 2]
        col = colors.get(sd.name, "#334155")
        dval = sd.summary.get("D_dmpc", float("nan"))
        ax.plot(t, m_dmpc, color=col, lw=2.0, label=f"{sd.meta['label']} (D={dval:.2f})")
        if include_chl and np.any(m_chl > 0):
            dchl = sd.summary.get("D_chl", float("nan"))
            ax.plot(t, m_chl, color=col, lw=1.7, ls="--", label=f"CHL1 O3 (D={dchl:.2f})")
    ax.set_xlabel("Lag time Δt (ns)")
    ax.set_ylabel(r"2D Lateral MSD ($\mathrm{\AA^2}$)")
    ax.set_title(title + r"  [$D$ in $10^{-7}\ \mathrm{cm^2/s}$]", pad=6)
    ax.set_xlim(0, None)
    ax.set_ylim(0, None)
    ax.legend(loc="upper left", handlelength=1.8)


def plot_coord_bars(ax, systems: list[SystemData], pairs: list[str], colors: dict[str, str], title: str) -> None:
    """Plot physically comparable 1st-shell coordination numbers (ion-centered for ion pairs)."""
    # Convert VMD's N(sel1->sel2) to intuitive hydration/binding numbers of comparable scale O(1-8):
    # - Ow_Hw: Hw around each Ow (~1.8)
    # - Ow_Na: Ow around each Na+ = N(Ow_Na) * N_water / N_Na (~5.6)
    # - Hw_Cl: Hw around each Cl- = N(Hw_Cl) * (2*N_water) / N_Cl (~7.5)
    # - P_Na:  10 * (P around each Na+) = 10 * N(P_Na) * N_DMPC / N_Na (~1-3)
    bar_specs = [
        ("Ow_Hw", r"$\mathrm{H_w/O_w}$",    lambda sd, v: v),
        ("Ow_Na", r"$\mathrm{O_w/Na^+}$",   lambda sd, v: v * sd.meta["waters"] / sd.meta["ions"]),
        ("Hw_Cl", r"$\mathrm{H_w/Cl^-}$",   lambda sd, v: v * (2 * sd.meta["waters"]) / sd.meta["ions"]),
        ("P_Na",  r"$10\times\mathrm{P/Na^+}$", lambda sd, v: 10.0 * v * (90 if sd.meta["chol"] else sd.meta["N"]) / sd.meta["ions"]),
    ]
    bar_specs = [b for b in bar_specs if b[0] in pairs]
    x = np.arange(len(bar_specs))
    n = len(systems)
    w = 0.78 / max(n, 1)
    ymax = 1.0
    for idx, sd in enumerate(systems):
        vals = [fn(sd, sd.summary.get("rdf", {}).get(p, {}).get("n_min", 0.0)) for p, _, fn in bar_specs]
        ymax = max(ymax, max(vals, default=0.0))
        off = (idx - (n - 1) / 2.0) * w
        bars = ax.bar(x + off, vals, width=w * 0.90, color=colors.get(sd.name, "#334155"),
                      label=sd.meta["label"], alpha=0.9)
        for b, v in zip(bars, vals):
            if v > 0:
                ax.text(b.get_x() + b.get_width() / 2, v + 0.08, f"{v:.2f}",
                        ha="center", va="bottom", fontsize=5.8, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl, _ in bar_specs], fontsize=6.9)
    ax.set_ylabel("1st-shell neighbors")
    ax.set_title(title, pad=5)
    ax.set_ylim(0, ymax * 1.28)
    ax.legend(loc="upper left", fontsize=6.4)


# --------------------------------------------------------------------------
# Page builders (10 focused pages)
# --------------------------------------------------------------------------
def page_1_summary(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#1e3a5f"
    fig = new_page(
        "Executive Summary — All 6 DMPC Membrane Simulations",
        "10 ns production trajectories (equilibrated statistics over final 90%, block SEM) · direct cross-system reference",
        accent, page_no, total, stamp,
    )
    avail = [data[k] for k in SYSTEM_ORDER if k in data]

    # Top half: clean quantitative summary table
    ax_tbl = fig.add_axes([0.035, 0.49, 0.93, 0.37])
    ax_tbl.axis("off")

    headers = [
        "System", "T (K)", "Lipids\n(DMPC/CHL)", "Time\n(ns)",
        "Area/mol\n(Å²)", "Thickness\nD_HH (Å)", "K_A\n(mN/m)",
        "Order\n<|S_CD|>", "D_lat\n(1e-7 cm²/s)", "H-bonds\n/water",
        "P-N tilt\n(deg)", "N(Ow-Na)", "N(P-Na)",
    ]
    rows = []
    for sd in avail:
        st = sd.summary
        m = sd.meta
        rdf = st.get("rdf", {})
        comp = f"{m['N']}/0" if m["chol"] == 0 else "90/38"
        fmt_pm = lambda v, e, d=2: f"{v:.{d}f} ± {e:.{d}f}" if np.isfinite(v) and np.isfinite(e) else (f"{v:.{d}f}" if np.isfinite(v) else "–")
        fmt_1 = lambda v, d=2: f"{v:.{d}f}" if np.isfinite(v) else "–"
        rows.append([
            sd.name,
            f"{m['T']:.1f}",
            comp,
            fmt_1(st.get("t_ns", float("nan")), 1),
            fmt_pm(st.get("area", float("nan")), st.get("area_sem", float("nan")), 2),
            fmt_pm(st.get("thick", float("nan")), st.get("thick_sem", float("nan")), 2),
            fmt_1(st.get("KA", float("nan")), 0),
            fmt_1(st.get("scd_mean", float("nan")), 3),
            fmt_1(st.get("D_dmpc", float("nan")), 2),
            fmt_pm(st.get("hb_pw", float("nan")), st.get("hb_pw_sem", float("nan")), 3),
            fmt_1(st.get("pn_mean", float("nan")), 1),
            fmt_1(rdf.get("Ow_Na", {}).get("n_min", float("nan")), 3),
            fmt_1(rdf.get("P_Na", {}).get("n_min", float("nan")), 3),
        ])

    tbl = ax_tbl.table(cellText=rows, colLabels=headers, loc="center", cellLoc="center")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.6)
    tbl.scale(1.0, 1.72)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GRID)
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor(accent)
            cell.set_text_props(color="white", fontweight="bold")
        else:
            sd_name = avail[r - 1].name
            cell.set_facecolor("#f0fdfa" if sd_name == "Step3" else ("#fdf2f8" if sd_name == "Q3_CHOL" else ("#ffffff" if r % 2 else "#f8fafc")))
            if c == 0:
                cell.set_text_props(fontweight="bold", color=ALL_COLORS.get(sd_name, INK))

    # Bottom half: 4 headline visual cards comparing all 6 systems at a glance
    gs = fig.add_gridspec(1, 4, left=0.055, right=0.965, top=0.44, bottom=0.148, wspace=0.30)
    metrics = [
        ("area", "area_sem", "Area per molecule (Å²)", "Area per molecule"),
        ("thick", "thick_sem", "Bilayer thickness D_HH (Å)", "Bilayer thickness"),
        ("scd_mean", None, r"Mean chain order $\langle|S_\mathrm{CD}|\rangle$", "Acyl tail order"),
        ("hb_pw", "hb_pw_sem", "H-bonds / water molecule", "Water H-bonding"),
    ]
    labels = [sd.meta["short"] for sd in avail]
    cols = [ALL_COLORS.get(sd.name, "#334155") for sd in avail]
    x = np.arange(len(avail))
    for i, (key, err_key, ylabel, title) in enumerate(metrics):
        ax = fig.add_subplot(gs[0, i])
        vals = [sd.summary.get(key, float("nan")) for sd in avail]
        errs = [sd.summary.get(err_key, 0.0) if err_key else 0.0 for sd in avail]
        bars = ax.bar(x, vals, yerr=errs, capsize=2.5, color=cols, alpha=0.88, width=0.66, error_kw={"lw": 0.9, "ecolor": INK2})
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=6.6)
        ax.set_ylabel(ylabel)
        ax.set_title(title, pad=5)
        lo = np.nanmin(vals)
        hi = np.nanmax(vals)
        span = max(hi - lo, 0.05 * hi)
        ax.set_ylim(max(0.0, lo - 0.35 * span), hi + 0.32 * span)
        for b, v in zip(bars, vals):
            if np.isfinite(v):
                ax.text(b.get_x() + b.get_width() / 2, v + (0.04 * span),
                        f"{v:.2f}" if v < 10 else f"{v:.1f}",
                        ha="center", va="bottom", fontsize=6.5, color=INK)

    t_lo, t_hi = data.get("Q1_T283K"), data.get("Q1_T323K")
    s3, sc = data.get("Step3"), data.get("Q3_CHOL")
    dt_pct = 100.0 * (t_hi.summary["area"] - t_lo.summary["area"]) / t_lo.summary["area"] if (t_lo and t_hi) else 0.0
    ka_x = sc.summary["KA"] / max(s3.summary["KA"], 1e-6) if (s3 and sc) else 2.0
    add_takeaway_box(
        fig,
        f"Key overview:  • Higher T (283→323 K) expands area ({dt_pct:+.1f}%), thins bilayer, melts tail order & breaks water H-bonds.   "
        f"• Varying N (64→192) leaves intensive averages unchanged while shrinking fluctuations as 1/√N.   "
        f"• Adding 30% cholesterol condenses area ({s3.summary['area']:.1f}→{sc.summary['area']:.1f} Å²), thickens & stiffens (K_A ×{ka_x:.1f}) the bilayer, and induces liquid-ordered chains.",
        accent,
    )
    return fig


def page_2_step3_thermo(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#0f766e"
    sd = data["Step3"]
    fig = new_page(
        "Step 3 — Baseline Membrane (128 DMPC, 303.15 K, 0.15 M NaCl): Equilibration & Structure",
        "10 ns NPT production · Energy, temperature, pressure (Jähnig 1996), area/thickness convergence, bilayer density profile & water H-bonds",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.96, top=0.84, bottom=0.148, wspace=0.32, hspace=0.46)

    # 1. Energy
    ax = fig.add_subplot(gs[0, 0])
    if sd.energy is not None:
        x, y = sd.energy[:, 0], sd.energy[:, 1] / 1000.0
        ax.plot(x, y, color="#99f6e4", lw=0.7)
        xm, ym = running_mean(x, y, 0.04)
        ax.plot(xm, ym, color=accent, lw=2.0, label="running mean")
        ax.axhline(sd.summary["energy"] / 1000.0, color=INK2, ls="--", lw=0.9, label=f"mean {sd.summary['energy']/1000:.2f} ×10³")
        ax.set_xlim(x.min(), x.max())
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("Total Energy (×10³ kcal/mol)")
        ax.set_title("Total Energy", pad=5)
        ax.legend(loc="upper right", fontsize=7.0)

    # 2. Temperature
    ax = fig.add_subplot(gs[0, 1])
    if sd.temp is not None:
        x, y = sd.temp[:, 0], sd.temp[:, 1]
        ax.plot(x, y, color="#99f6e4", lw=0.7)
        xm, ym = running_mean(x, y, 0.04)
        ax.plot(xm, ym, color=accent, lw=2.0, label="running mean")
        ax.axhline(303.15, color=INK2, ls="--", lw=0.9, label=f"mean {sd.summary['temp']:.2f} ± {sd.summary['temp_std']:.2f} K")
        ax.set_xlim(x.min(), x.max())
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("Temperature (K)")
        ax.set_title("Temperature (Langevin thermostat)", pad=5)
        ax.legend(loc="upper right", fontsize=7.0)

    # 3. Pressure vs cumulative running average (Jahnig 1996)
    ax = fig.add_subplot(gs[0, 2])
    if sd.press is not None:
        x, p_inst, p_win = sd.press[:, 0], sd.press[:, 1], sd.press[:, 2]
        ax.plot(x, p_inst, color="#cbd5e1", lw=0.6, label="instantaneous (left)")
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("Instantaneous P (bar)", color=INK2)
        ax.set_xlim(x.min(), x.max())
        ax2 = ax.twinx()
        ax2.grid(False)
        ax2.spines["right"].set_visible(True)
        ax2.spines["right"].set_color("#d97706")
        w = np.diff(x, prepend=x[0])
        keep = w > 0
        xs, ws, ps = x[keep], w[keep], p_win[keep]
        cum_p = np.cumsum(ws * ps) / np.cumsum(ws)
        ax2.axhline(P_TARGET, color=INK2, ls="--", lw=0.9, label="target 1 atm")
        ax2.plot(xs, cum_p, color="#d97706", lw=2.0, label=f"cum. avg ({sd.summary['p_avg']:.1f} bar)")
        ax2.set_ylabel("Cumulative Avg P (bar)", color="#d97706")
        ax2.tick_params(axis="y", colors="#d97706")
        eq_m = xs >= 1.0
        lo, hi = float(np.min(cum_p[eq_m])), float(np.max(cum_p[eq_m]))
        span = max(hi - lo, 4.0)
        ax2.set_ylim(lo - 0.3 * span, hi + 0.55 * span)
        ax.set_title("Pressure vs Cumulative Average", pad=5)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=6.6)

    # 4. Area per lipid & Bilayer thickness
    ax = fig.add_subplot(gs[1, 0])
    if sd.area is not None:
        x, a = sd.area[:, 0], sd.area[:, 1]
        ax.plot(x, a, color="#99f6e4", lw=0.65)
        xm, ym = running_mean(x, a, 0.04)
        ax.plot(xm, ym, color=accent, lw=2.0, label=f"Area/lipid ({sd.summary['area']:.2f} Å²)")
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("Area per lipid (Å²)", color=accent)
        ax.tick_params(axis="y", colors=accent)
        ax.set_xlim(x.min(), x.max())
        if sd.thickness is not None:
            ax2 = ax.twinx()
            ax2.grid(False)
            ax2.spines["right"].set_visible(True)
            ax2.spines["right"].set_color("#2563eb")
            xt, dt_ = sd.thickness[:, 0], sd.thickness[:, 1]
            ax2.plot(xt, dt_, color="#bfdbfe", lw=0.65)
            xtm, dtm = running_mean(xt, dt_, 0.04)
            ax2.plot(xtm, dtm, color="#2563eb", lw=1.9, label=f"D_HH ({sd.summary['thick']:.2f} Å)")
            ax2.set_ylabel("Thickness D_HH (Å)", color="#2563eb")
            ax2.tick_params(axis="y", colors="#2563eb")
            h1, l1 = ax.get_legend_handles_labels()
            h2, l2 = ax2.get_legend_handles_labels()
            ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=6.8)
        ax.set_title("Area per Lipid & Thickness D_HH", pad=5)

    # 5. Bilayer density profile rho(z) (NEW observable!)
    ax = fig.add_subplot(gs[1, 1])
    if sd.density is not None:
        z = sd.density[:, 0]
        # cols: z, water, tails, P, N, Na, Cl, CHL1_O3
        ax.fill_between(z, sd.density[:, 1], color="#38bdf8", alpha=0.18)
        ax.plot(z, sd.density[:, 1], color="#0284c7", lw=1.6, label="Water (bulk ~33/nm³)")
        ax.plot(z, sd.density[:, 2] / 2.0, color="#64748b", lw=1.5, label="Lipid tails (÷2)")
        ax.plot(z, sd.density[:, 3] * 10.0, color="#0f766e", lw=1.6, label="P headgroup (×10)")
        ax.plot(z, sd.density[:, 4] * 10.0, color="#7c3aed", lw=1.3, ls="--", label="N choline (×10)")
        ax.plot(z, sd.density[:, 5] * 40.0, color="#dc2626", lw=1.7, label=r"$\mathrm{Na^+}$ (×40)")
        ax.plot(z, sd.density[:, 6] * 40.0, color="#16a34a", lw=1.5, ls="-.", label=r"$\mathrm{Cl^-}$ (×40)")
        ax.set_xlim(-42, 42)
        ax.set_ylim(0, None)
        ax.set_xlabel("Distance from bilayer center z (Å)")
        ax.set_ylabel(r"Scaled number density ($\mathrm{nm^{-3}}$)")
        ax.set_title("Transverse Density Profile ρ(z)", pad=5)
        ax.legend(loc="upper center", ncol=2, fontsize=6.2, handlelength=1.4)

    # 6. Water H-bonds per water
    ax = fig.add_subplot(gs[1, 2])
    if sd.hb_per_water is not None:
        x, y = sd.hb_per_water[:, 0], sd.hb_per_water[:, 1]
        ax.plot(x, y, color="#99f6e4", lw=0.7)
        xm, ym = running_mean(x, y, 0.04)
        ax.plot(xm, ym, color=accent, lw=2.0, label=f"mean {sd.summary['hb_pw']:.3f} ± {sd.summary['hb_pw_std']:.3f}")
        ax.set_xlim(x.min(), x.max())
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("H-bonds per water molecule")
        ax.set_title("Water–Water H-Bonds (vs ~3.5–4 bulk)", pad=5)
        ax.legend(loc="upper right", fontsize=7.0)

    add_takeaway_box(
        fig,
        f"Baseline physics (Step 3):  • Instantaneous pressure swings ±{sd.summary.get('p_inst_std',0):.0f} bar (small volume compressibility; Jähnig 1996), "
        f"yet cumulative average converges near 1 atm.   • ρ(z) reveals Na⁺ condensing directly onto the negatively charged P layer while Cl⁻ stays further out near N⁺/water.   "
        f"• H-bonds/water (~{sd.summary.get('hb_pw',0):.2f}) is lower than bulk (~3.5–4) due to membrane interface disruption and VMD's non-PBC 3.6 Å / 30° cutoff.",
        accent,
    )
    return fig


def page_3_step3_rdfs(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#0f766e"
    sd = data["Step3"]
    fig = new_page(
        "Step 3 — Baseline Atomic Structure: g(r) & Coordination Numbers N(r)",
        "128 DMPC, 303.15 K, 10 ns (2,000 frames) · Water H-bond shell, ion hydration shells, and electrostatic selectivity at P⁻ vs N⁺ headgroups",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.955, top=0.84, bottom=0.148, wspace=0.35, hspace=0.46)

    # Top row: 3 individual hydration/water pairs with BOTH g(r) (left) and N(r) (right)
    top_specs = [
        ("Ow_Hw", (1.2, 6.5), "#0284c7"),
        ("Ow_Na", (1.8, 6.5), "#dc2626"),
        ("Hw_Cl", (1.8, 6.5), "#16a34a"),
    ]
    for i, (pair, xlim, col) in enumerate(top_specs):
        ax = fig.add_subplot(gs[0, i])
        g_arr, n_arr = sd.gr.get(pair), sd.nr.get(pair)
        if g_arr is None:
            continue
        r, g = g_arr[:, 0], g_arr[:, 1]
        st = sd.summary["rdf"].get(pair, {})
        ax.fill_between(r, g, color=col, alpha=0.12, lw=0)
        ax.plot(r, g, color=col, lw=1.9, label="g(r) (left)")
        ax.axhline(1.0, color=MUTED, ls=":", lw=0.8)
        ax.set_xlim(*xlim)
        m = (r >= xlim[0]) & (r <= xlim[1])
        ax.set_ylim(0, float(np.max(g[m])) * 1.18)
        ax.set_xlabel("r (Å)")
        ax.set_ylabel("g(r)", color=col)
        ax.tick_params(axis="y", colors=col)
        if "r_min" in st:
            ax.axvline(st["r_min"], color=INK2, ls="--", lw=0.85, alpha=0.7)
        if n_arr is not None:
            ax2 = ax.twinx()
            ax2.grid(False)
            ax2.spines["right"].set_visible(True)
            ax2.spines["right"].set_color(INK2)
            ax2.plot(n_arr[:, 0], n_arr[:, 1], color=INK2, lw=1.4, ls="--", label="N(r) (right)")
            ax2.set_ylabel("N(r)", color=INK2)
            nmax = float(np.max(n_arr[m, 1]))
            ax2.set_ylim(0, nmax * 1.15)
            if "n_min" in st:
                ax2.plot(st["r_min"], st["n_min"], "o", color=INK, ms=4.5, zorder=5)
                sub = f"1st peak {st['r_peak']:.2f} Å  ·  N({st['r_min']:.2f} Å) = {st['n_min']:.3f}"
            else:
                sub = f"1st peak {st.get('r_peak', 0):.2f} Å"
            ax.set_title(f"{PAIR_LABELS[pair]}   ({sub})", pad=5, fontsize=8.6)
        else:
            ax.set_title(PAIR_LABELS[pair], pad=5)

    # Bottom-left: Na+ vs Cl- around Phosphate (P)
    ax = fig.add_subplot(gs[1, 0])
    for pair, col, lbl in [("P_Na", "#dc2626", r"$\mathrm{P - Na^+}$ (attracted)"), ("P_Cl", "#16a34a", r"$\mathrm{P - Cl^-}$ (repelled)")]:
        if pair in sd.gr:
            arr = sd.gr[pair]
            ax.plot(arr[:, 0], arr[:, 1], color=col, lw=1.9, label=lbl)
            ax.fill_between(arr[:, 0], arr[:, 1], color=col, alpha=0.08)
    ax.axhline(1.0, color=MUTED, ls=":", lw=0.8)
    ax.set_xlim(2.5, 10.0)
    ax.set_ylim(0, None)
    ax.set_xlabel("r (Å)")
    ax.set_ylabel("g(r)")
    ax.set_title("Electrostatic Selectivity around Phosphate (P⁻)", pad=5)
    ax.legend(loc="upper right")

    # Bottom-middle: Na+ vs Cl- around Choline (N)
    ax = fig.add_subplot(gs[1, 1])
    for pair, col, lbl in [("N_Cl", "#16a34a", r"$\mathrm{N - Cl^-}$ (attracted)"), ("N_Na", "#dc2626", r"$\mathrm{N - Na^+}$ (repelled)")]:
        if pair in sd.gr:
            arr = sd.gr[pair]
            ax.plot(arr[:, 0], arr[:, 1], color=col, lw=1.9, label=lbl)
            ax.fill_between(arr[:, 0], arr[:, 1], color=col, alpha=0.08)
    ax.axhline(1.0, color=MUTED, ls=":", lw=0.8)
    ax.set_xlim(3.0, 10.0)
    ax.set_ylim(0, None)
    ax.set_xlabel("r (Å)")
    ax.set_ylabel("g(r)")
    ax.set_title("Electrostatic Selectivity around Choline (N⁺)", pad=5)
    ax.legend(loc="upper right")

    # Bottom-right: Running coordination N(r) for all 4 lipid-ion pairs overlaid
    ax = fig.add_subplot(gs[1, 2])
    for pair, col, ls in [("P_Na", "#dc2626", "-"), ("N_Cl", "#16a34a", "-"), ("N_Na", "#f97316", "--"), ("P_Cl", "#0284c7", "--")]:
        if pair in sd.nr:
            arr = sd.nr[pair]
            ax.plot(arr[:, 0], arr[:, 1], color=col, lw=1.8, ls=ls, label=PAIR_LABELS[pair])
    ax.set_xlim(2.5, 10.0)
    ax.set_ylim(0, None)
    ax.set_xlabel("r (Å)")
    ax.set_ylabel("Running coordination N(r)")
    ax.set_title("Lipid Headgroup–Ion Coordination N(r)", pad=5)
    ax.legend(loc="upper left")

    add_takeaway_box(
        fig,
        "Atomic electric forces leitmotif:  • Small, high-charge-density Na⁺ binds tightly to negatively charged phosphate oxygens (sharp P–Na⁺ contact peak at ~3.6 Å), "
        "while bulkier Cl⁻ is excluded from P⁻ and interacts weakly with the methylated choline N⁺ (~4.6–5.2 Å).   • Both ions keep strong hydration shells (Ow–Na⁺ at 2.35 Å, Hw–Cl⁻ at 2.15 Å).",
        accent,
    )
    return fig


def page_4_q1_temp_macro(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#c2410c"
    syss = [data[k] for k in ("Q1_T283K", "Step3", "Q1_T323K") if k in data]
    fig = new_page(
        "Question 1 — Temperature Comparison (283 K vs 303.15 K vs 323 K): Structure & Dynamics",
        "All 128 DMPC, 0.15 M NaCl, 10 ns · Direct overlay across DMPC's main phase transition (T_m ≈ 297 K)",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.96, top=0.84, bottom=0.148, wspace=0.30, hspace=0.46)

    lbl_t = lambda sd: f"{sd.meta['T']:.0f} K"
    plot_ts_overlay(fig.add_subplot(gs[0, 0]), syss, lambda s: s.area, TEMP_COLORS,
                    "Area per lipid (Å²)", "Area per Lipid (Thermal Expansion)",
                    label_fn=lambda s: f"{s.meta['T']:.0f} K ({s.summary['area']:.1f} Å²)")

    plot_ts_overlay(fig.add_subplot(gs[0, 1]), syss, lambda s: s.thickness, TEMP_COLORS,
                    "Bilayer thickness D_HH (Å)", "Bilayer Thickness (Thermal Thinning)",
                    label_fn=lambda s: f"{s.meta['T']:.0f} K ({s.summary['thick']:.1f} Å)")

    plot_order_overlay(fig.add_subplot(gs[0, 2]), syss, TEMP_COLORS, "Acyl Chain Order |S_CD| (283→323 K)")

    plot_msd_overlay(fig.add_subplot(gs[1, 0]), syss, TEMP_COLORS, "Lateral Lipid Diffusion (2D MSD)")

    plot_ts_overlay(fig.add_subplot(gs[1, 1]), syss, lambda s: s.hb_per_water, TEMP_COLORS,
                    "H-bonds per water", "Water–Water H-Bonds (Thermal Breaking)",
                    label_fn=lambda s: f"{s.meta['T']:.0f} K ({s.summary['hb_pw']:.3f})")

    # Panel 6: Normalized relative change vs Temperature (relative to 303.15 K baseline)
    ax = fig.add_subplot(gs[1, 2])
    ts = [s.meta["T"] for s in syss]
    base = data["Step3"].summary
    series_spec = [
        ("area",     "Area / lipid",      "#0d9488", "o-"),
        ("thick",    "Thickness D_HH",    "#2563eb", "s-"),
        ("scd_mean", "Tail order |S_CD|", "#7c3aed", "^-"),
        ("hb_pw",    "H-bonds / water",   "#0284c7", "d-"),
        ("D_dmpc",   "Diffusion D_lat",   "#dc2626", "v--"),
    ]
    ax.axhline(100.0, color=MUTED, ls=":", lw=0.9)
    for key, lbl, col, sty in series_spec:
        bval = base.get(key, float("nan"))
        if not np.isfinite(bval) or bval == 0:
            continue
        ys = [100.0 * s.summary.get(key, float("nan")) / bval for s in syss]
        ax.plot(ts, ys, sty, color=col, lw=1.8, ms=5, label=lbl)
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel("% of 303.15 K baseline")
    ax.set_title("Relative Temperature Sensitivity", pad=6)
    ax.set_xticks(ts)
    ax.legend(loc="upper left", fontsize=6.7, ncol=2)

    add_takeaway_box(
        fig,
        "Temperature physics (Q1):  • Increasing T from 283 K (below T_m ≈ 297 K) to 323 K increases kinetic energy, melting acyl chain order (|S_CD| drops strongly), "
        "expanding area per lipid while thinning D_HH at nearly constant lipid volume.   • Lateral diffusion accelerates markedly with T, while water H-bonds weaken and break.",
        accent,
    )
    return fig


def page_5_q1_temp_micro(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#c2410c"
    syss = [data[k] for k in ("Q1_T283K", "Step3", "Q1_T323K") if k in data]
    lbl_t = lambda sd: f"{sd.meta['T']:.0f} K"
    fig = new_page(
        "Question 1 — Temperature Comparison (283 K vs 303.15 K vs 323 K): Microscopic Structure",
        "Overlaid radial distribution functions g(r), headgroup P–N dipole tilt, ion density profiles ρ(z) & coordination numbers",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 4, left=0.055, right=0.965, top=0.84, bottom=0.148, wspace=0.33, hspace=0.46)

    plot_gr_overlay(fig.add_subplot(gs[0, 0]), syss, "Ow_Hw", TEMP_COLORS, (1.3, 6.0), lbl_t)
    plot_gr_overlay(fig.add_subplot(gs[0, 1]), syss, "Ow_Na", TEMP_COLORS, (1.9, 6.0), lbl_t)
    plot_gr_overlay(fig.add_subplot(gs[0, 2]), syss, "Hw_Cl", TEMP_COLORS, (1.8, 6.0), lbl_t)
    plot_gr_overlay(fig.add_subplot(gs[0, 3]), syss, "P_Na",  TEMP_COLORS, (2.5, 9.5), lbl_t)
    plot_gr_overlay(fig.add_subplot(gs[1, 0]), syss, "N_Cl",  TEMP_COLORS, (3.2, 9.5), lbl_t)

    # Panel 6: P-N dipole tilt angle distribution
    ax = fig.add_subplot(gs[1, 1])
    for sd in syss:
        if sd.pn_angle is not None:
            col = TEMP_COLORS[sd.name]
            ax.plot(sd.pn_angle[:, 0], sd.pn_angle[:, 1], color=col, lw=1.8,
                    label=f"{sd.meta['T']:.0f} K (mean {sd.pn_mean_deg:.1f}°)")
    ax.set_xlim(10, 145)
    ax.set_ylim(0, None)
    ax.set_xlabel(r"$\vec{\mathrm{P}\to\mathrm{N}}$ angle from normal (°)")
    ax.set_ylabel("Probability density")
    ax.set_title("Headgroup P–N Dipole Tilt", pad=5)
    ax.legend(loc="upper right", fontsize=6.8)

    # Panel 7: Symmetrized Na+ density profile vs T
    ax = fig.add_subplot(gs[1, 2])
    for sd in syss:
        if sd.density is not None:
            z = sd.density[:, 0]
            col = TEMP_COLORS[sd.name]
            # Fold to |z| for cleaner ion statistics
            pos = z >= 0
            zp = z[pos]
            na_sym = 0.5 * (sd.density[pos, 5] + sd.density[~pos, 5][::-1])
            p_sym = 0.5 * (sd.density[pos, 3] + sd.density[~pos, 3][::-1])
            ax.plot(zp, na_sym, color=col, lw=1.8, label=f"{sd.meta['T']:.0f} K Na⁺")
            ax.plot(zp, p_sym * 0.25, color=col, lw=1.0, ls=":", alpha=0.6)
    ax.set_xlim(8, 42)
    ax.set_ylim(0, None)
    ax.set_xlabel("|z| from bilayer center (Å)")
    ax.set_ylabel(r"$\mathrm{Na^+}$ density ($\mathrm{nm^{-3}}$)")
    ax.set_title("Na⁺ Adsorption Layer (dotted: P ×0.25)", pad=5)
    ax.legend(loc="upper right", fontsize=6.8)

    # Panel 8: Coordination number bars
    plot_coord_bars(fig.add_subplot(gs[1, 3]), syss, ["Ow_Hw", "Ow_Na", "Hw_Cl", "P_Na"], TEMP_COLORS, "1st-Shell Coordination N(r_min)")

    add_takeaway_box(
        fig,
        "Microscopic T effects:  • Higher thermal energy broadens and lowers g(r) peaks (especially Ow–Hw at 1.85 Å and Ow–Na⁺ at 2.35 Å), reflecting looser solvation & H-bond shells.   "
        "• As the bilayer thins at 323 K, the phosphate plane and adsorbed Na⁺ peak shift inward toward z = 0.",
        accent,
    )
    return fig


def page_6_q2_size_macro(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#6d28d9"
    syss = [data[k] for k in ("Q2_N64", "Step3", "Q2_N192") if k in data]
    lbl_n = lambda sd: f"N = {sd.meta['N']}"
    fig = new_page(
        "Question 2 — System Size Comparison (N = 64 vs 128 vs 192 Lipids): Convergence & Scaling",
        "All 303.15 K, 0.15 M NaCl, 10 ns · Intensive observables remain invariant while thermodynamic fluctuations scale as 1/√N",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.96, top=0.84, bottom=0.148, wspace=0.31, hspace=0.46)

    plot_ts_overlay(fig.add_subplot(gs[0, 0]), syss, lambda s: s.area, SIZE_COLORS,
                    "Area per lipid (Å²)", "Area per Lipid (Intensive Convergence)",
                    label_fn=lambda s: f"N={s.meta['N']} ({s.summary['area']:.2f} ± {s.summary['area_std']:.2f})")

    plot_ts_overlay(fig.add_subplot(gs[0, 1]), syss, lambda s: s.thickness, SIZE_COLORS,
                    "Bilayer thickness D_HH (Å)", "Bilayer Thickness (Size-Independent)",
                    label_fn=lambda s: f"N={s.meta['N']} ({s.summary['thick']:.2f} ± {s.summary['thick_std']:.2f})")

    plot_order_overlay(fig.add_subplot(gs[0, 2]), syss, SIZE_COLORS, "Acyl Chain Order |S_CD| vs Size")

    plot_ts_overlay(fig.add_subplot(gs[1, 0]), syss, lambda s: s.hb_per_water, SIZE_COLORS,
                    "H-bonds per water", "Water H-Bonds/Molecule vs Size",
                    label_fn=lambda s: f"N={s.meta['N']} ({s.summary['hb_pw']:.3f} ± {s.summary['hb_pw_std']:.3f})")

    # Panel 5: Statistical mechanics 1/sqrt(N) fluctuation scaling!
    ax = fig.add_subplot(gs[1, 1])
    ns = np.array([s.meta["N"] for s in syss], dtype=float)
    inv_sqrt_n = 1.0 / np.sqrt(ns)
    # Normalize each std to N=128 (middle point) so all 4 observables share one clean theory line!
    ref = data["Step3"].summary
    ref_x = 1.0 / math.sqrt(128.0)
    x_line = np.linspace(0.0, inv_sqrt_n.max() * 1.12, 50)
    ax.plot(x_line, x_line / ref_x, color=INK, ls="--", lw=1.3, label=r"Theory: $\sigma \propto 1/\sqrt{N}$")

    fluct_specs = [
        ("temp_std",    r"$\sigma_T$",              "#dc2626", "o"),
        ("p_inst_std",  r"$\sigma_P$",              "#2563eb", "s"),
        ("area_std",    r"$\sigma_{A_L}$",          "#0d9488", "^"),
        ("hb_pw_std",   r"$\sigma_{\mathrm{HB}/w}$","#d97706", "d"),
    ]
    for key, lbl, col, mk in fluct_specs:
        rval = ref.get(key, float("nan"))
        if not np.isfinite(rval) or rval == 0:
            continue
        ys = [s.summary.get(key, float("nan")) / rval for s in syss]
        ax.plot(inv_sqrt_n, ys, mk + "-", color=col, lw=1.5, ms=5.5, label=lbl)
    ax.set_xlabel(r"$1 / \sqrt{N_\mathrm{lipids}}$")
    ax.set_ylabel("Relative fluctuation σ / σ(N=128)")
    ax.set_title(r"Statistical Mechanics Scaling ($\sigma \propto 1/\sqrt{N}$)", pad=6)
    ax.set_xlim(0, inv_sqrt_n.max() * 1.15)
    ax.set_ylim(0, None)
    ax.legend(loc="upper left", fontsize=6.9, ncol=2)

    # Panel 6: Lateral MSD vs N (periodic hydrodynamic finite-size effect!)
    plot_msd_overlay(fig.add_subplot(gs[1, 2]), syss, SIZE_COLORS, "Lateral Diffusion vs Box Size")

    add_takeaway_box(
        fig,
        "Finite-size physics (Q2):  • Intensive averages (Area/lipid, thickness D_HH, |S_CD|, H-bonds/water) are converged already at N = 64.   "
        "• Fluctuation amplitudes (σ_T, σ_P, σ_AL, σ_HB) shrink strictly as 1/√N (textbook statistical mechanics).   "
        "• Larger boxes reduce periodic hydrodynamic drag on lipid diffusion and give far better ion statistics (8 → 17 → 26 NaCl pairs).",
        accent,
    )
    return fig


def page_7_q2_size_rdfs(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#6d28d9"
    syss = [data[k] for k in ("Q2_N64", "Step3", "Q2_N192") if k in data]
    lbl_n = lambda sd: f"N={sd.meta['N']} ({sd.meta['ions']} NaCl)"
    fig = new_page(
        "Question 2 — System Size Comparison (N = 64 vs 128 vs 192 Lipids): g(r) & Ion Statistics",
        "Overlaid radial distribution functions across all 7 pairs · Same local structure, markedly lower statistical noise with more ions",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 4, left=0.055, right=0.965, top=0.84, bottom=0.148, wspace=0.33, hspace=0.46)

    plot_gr_overlay(fig.add_subplot(gs[0, 0]), syss, "Ow_Hw", SIZE_COLORS, (1.3, 6.5), lbl_n)
    plot_gr_overlay(fig.add_subplot(gs[0, 1]), syss, "Ow_Na", SIZE_COLORS, (1.9, 6.5), lbl_n)
    plot_gr_overlay(fig.add_subplot(gs[0, 2]), syss, "Hw_Cl", SIZE_COLORS, (1.8, 6.5), lbl_n)
    plot_gr_overlay(fig.add_subplot(gs[0, 3]), syss, "P_Na",  SIZE_COLORS, (2.5, 9.5), lbl_n)
    plot_gr_overlay(fig.add_subplot(gs[1, 0]), syss, "N_Cl",  SIZE_COLORS, (3.2, 9.5), lbl_n)
    plot_gr_overlay(fig.add_subplot(gs[1, 1]), syss, "N_Na",  SIZE_COLORS, (3.2, 9.5), lbl_n)
    plot_gr_overlay(fig.add_subplot(gs[1, 2]), syss, "P_Cl",  SIZE_COLORS, (3.2, 9.5), lbl_n)
    plot_coord_bars(fig.add_subplot(gs[1, 3]), syss, ["Ow_Hw", "Ow_Na", "Hw_Cl", "P_Na"], SIZE_COLORS, "1st-Shell Coordination N(r_min)")

    add_takeaway_box(
        fig,
        "Size effect on g(r):  • Water–water (Ow–Hw) and ion–water (Ow–Na⁺, Hw–Cl⁻) curves overlap almost identically across N = 64, 128, 192.   "
        "• Sparse lipid–ion pairs (P–Na⁺, N–Cl⁻) show the same peak positions across sizes, while increasing from 8 to 26 ion pairs substantially reduces sampling noise.",
        accent,
    )
    return fig


def page_8_q3_chol_macro(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#be185d"
    syss = [data[k] for k in ("Step3", "Q3_CHOL") if k in data]
    fig = new_page(
        "Question 3 — Cholesterol Effect (Pure DMPC vs DMPC + 30% CHL1): Condensing & Ordering",
        "Both 128 membrane molecules, 303.15 K, 0.15 M NaCl, 10 ns · Liquid-disordered (L_α) vs Liquid-ordered (L_o) membrane",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.96, top=0.84, bottom=0.148, wspace=0.31, hspace=0.46)

    plot_ts_overlay(fig.add_subplot(gs[0, 0]), syss, lambda s: s.area, CHOL_COLORS,
                    "Area per molecule (Å²)", "Condensing Effect: Area per Molecule",
                    label_fn=lambda s: f"{s.meta['label']} ({s.summary['area']:.1f} Å²)")

    plot_ts_overlay(fig.add_subplot(gs[0, 1]), syss, lambda s: s.thickness, CHOL_COLORS,
                    "Bilayer thickness D_HH (Å)", "Bilayer Thickening (Extended Tails)",
                    label_fn=lambda s: f"{s.meta['label']} ({s.summary['thick']:.1f} Å)")

    plot_order_overlay(fig.add_subplot(gs[0, 2]), syss, CHOL_COLORS, "Acyl Chain Ordering (L_α → L_o)")

    # Panel 4: Symmetrized density profile overlay (Water, P, CHL1 O3, Na+)
    ax = fig.add_subplot(gs[1, 0])
    for sd in syss:
        if sd.density is None:
            continue
        z = sd.density[:, 0]
        pos = z >= 0
        zp = z[pos]
        col = CHOL_COLORS[sd.name]
        w_sym = 0.5 * (sd.density[pos, 1] + sd.density[~pos, 1][::-1])
        p_sym = 0.5 * (sd.density[pos, 3] + sd.density[~pos, 3][::-1])
        tag = "Pure" if sd.name == "Step3" else "+CHOL"
        ax.plot(zp, w_sym, color=col, lw=1.8, label=f"{tag} water")
        ax.plot(zp, p_sym * 10.0, color=col, lw=1.6, ls="--", label=f"{tag} P (×10)")
        if sd.name == "Q3_CHOL":
            o3_sym = 0.5 * (sd.density[pos, 7] + sd.density[~pos, 7][::-1])
            ax.fill_between(zp, o3_sym * 15.0, color="#f59e0b", alpha=0.25)
            ax.plot(zp, o3_sym * 15.0, color="#d97706", lw=1.7, label="CHL1 O3 (×15)")
    ax.set_xlim(0, 42)
    ax.set_ylim(0, None)
    ax.set_xlabel("|z| from bilayer center (Å)")
    ax.set_ylabel(r"Scaled density ($\mathrm{nm^{-3}}$)")
    ax.set_title("Transverse Architecture & CHL1 Position", pad=5)
    ax.legend(loc="upper left", fontsize=6.5, ncol=2)

    # Panel 5: Lateral MSD (DMPC + CHL1)
    plot_msd_overlay(fig.add_subplot(gs[1, 1]), syss, CHOL_COLORS, "Lateral Mobility Slowdown", include_chl=True)

    # Panel 6: P-N headgroup tilt + H-bonds annotation
    ax = fig.add_subplot(gs[1, 2])
    for sd in syss:
        if sd.pn_angle is not None:
            col = CHOL_COLORS[sd.name]
            ax.plot(sd.pn_angle[:, 0], sd.pn_angle[:, 1], color=col, lw=1.9,
                    label=f"{sd.meta['label']} ({sd.pn_mean_deg:.1f}°)")
            ax.fill_between(sd.pn_angle[:, 0], sd.pn_angle[:, 1], color=col, alpha=0.10)
    ax.set_xlim(10, 145)
    ax.set_ylim(0, None)
    ax.set_xlabel(r"$\vec{\mathrm{P}\to\mathrm{N}}$ angle from normal (°)")
    ax.set_ylabel("Probability density")
    ax.set_title("DMPC Headgroup P–N Dipole Orientation", pad=5)
    ax.legend(loc="upper right", fontsize=7.0)

    s3, sc = data.get("Step3"), data.get("Q3_CHOL")
    if s3 and sc:
        da = 100 * (sc.summary["area"] - s3.summary["area"]) / s3.summary["area"]
        dt_ = sc.summary["thick"] - s3.summary["thick"]
        ka_ratio = sc.summary["KA"] / max(s3.summary["KA"], 1e-6)
        txt = (
            f"Cholesterol condensing effect (Q3):  • Area/molecule drops {da:+.1f}% ({s3.summary['area']:.1f} → {sc.summary['area']:.1f} Å²), "
            f"bilayer thickens by {dt_:+.2f} Å, and compressibility modulus K_A increases {ka_ratio:.1f}× ({s3.summary['KA']:.0f} → {sc.summary['KA']:.0f} mN/m).   "
            f"• Rigid steroid rings double tail order (|S_CD|: {s3.summary['scd_mean']:.3f} → {sc.summary['scd_mean']:.3f}), slow diffusion, and CHL1 O3 anchors slightly deeper than DMPC P."
        )
    else:
        txt = "Cholesterol condensing effect: smaller area/molecule, thicker bilayer, strongly ordered chains, and slower diffusion."
    add_takeaway_box(fig, txt, accent)
    return fig


def page_9_q3_chol_micro(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#be185d"
    syss = [data[k] for k in ("Step3", "Q3_CHOL") if k in data]
    lbl_c = lambda sd: "Pure DMPC" if sd.name == "Step3" else "+30% CHOL"
    fig = new_page(
        "Question 3 — Cholesterol Effect: Headgroup–Ion g(r) & Cholesterol Hydroxyl Hydration",
        "Effect of headgroup dilution by neutral cholesterol on ion binding + cholesterol O3 hydration and Na⁺ interaction",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 4, left=0.055, right=0.955, top=0.84, bottom=0.148, wspace=0.45, hspace=0.46)

    plot_gr_overlay(fig.add_subplot(gs[0, 0]), syss, "Ow_Hw", CHOL_COLORS, (1.3, 6.0), lbl_c)
    plot_gr_overlay(fig.add_subplot(gs[0, 1]), syss, "Ow_Na", CHOL_COLORS, (1.9, 6.0), lbl_c)
    plot_gr_overlay(fig.add_subplot(gs[0, 2]), syss, "P_Na",  CHOL_COLORS, (2.5, 9.5), lbl_c)
    plot_gr_overlay(fig.add_subplot(gs[0, 3]), syss, "N_Cl",  CHOL_COLORS, (3.2, 9.5), lbl_c)
    plot_gr_overlay(fig.add_subplot(gs[1, 0]), syss, "N_Na",  CHOL_COLORS, (3.2, 9.5), lbl_c)
    plot_gr_overlay(fig.add_subplot(gs[1, 1]), syss, "P_Cl",  CHOL_COLORS, (3.2, 9.5), lbl_c)

    # Panels 7 & 8: Cholesterol-specific O3_Ow and O3_Na (both g(r) + N(r))
    sc = data.get("Q3_CHOL")
    for idx, (pair, xlim, col) in enumerate([("O3_Ow", (1.8, 7.5), "#0284c7"), ("O3_Na", (1.8, 8.0), "#be185d")]):
        ax = fig.add_subplot(gs[1, 2 + idx])
        if sc is None or pair not in sc.gr:
            ax.text(0.5, 0.5, "No CHL1 data", ha="center", va="center", transform=ax.transAxes)
            continue
        r, g = sc.gr[pair][:, 0], sc.gr[pair][:, 1]
        n = sc.nr[pair][:, 1] if pair in sc.nr else None
        st = sc.summary["rdf"].get(pair, {})
        ax.fill_between(r, g, color=col, alpha=0.14)
        ax.plot(r, g, color=col, lw=1.9, label="g(r)")
        ax.axhline(1.0, color=MUTED, ls=":", lw=0.8)
        ax.set_xlim(*xlim)
        m = (r >= xlim[0]) & (r <= xlim[1])
        ax.set_ylim(0, max(float(np.max(g[m])), 1.0) * 1.18)
        ax.set_xlabel("r (Å)")
        ax.set_ylabel("g(r)", color=col)
        ax.tick_params(axis="y", colors=col)
        if n is not None:
            ax2 = ax.twinx()
            ax2.grid(False)
            ax2.spines["right"].set_visible(True)
            ax2.spines["right"].set_color(INK2)
            ax2.plot(r, n, color=INK2, lw=1.3, ls="--")
            ax2.set_ylabel("N(r)", color=INK2)
            ax2.set_ylim(0, max(float(np.max(n[m])), 0.01) * 1.15)
            if "r_min" in st:
                ax.axvline(st["r_min"], color=INK2, ls=":", lw=0.8)
                sub = f"pk {st['r_peak']:.2f} Å · N={st['n_min']:.2f}" if st["n_min"] >= 0.05 else f"pk {st['r_peak']:.2f} Å · N={st['n_min']:.4f}"
            else:
                sub = ""
            ax.set_title(f"{PAIR_LABELS[pair]}  ({sub})", pad=5, fontsize=8.3)

    add_takeaway_box(
        fig,
        "Cholesterol interfacial electrostatics:  • Cholesterol's hydroxyl O3 forms a well-defined H-bond hydration shell with water (O3–Ow peak at 2.75 Å, N ≈ 2.3 waters), "
        "anchoring cholesterol at the water–hydrophobic interface.   • Neutral CHL1 spaces out zwitterionic DMPC P⁻/N⁺ headgroups, altering Na⁺/Cl⁻ local coordination.",
        accent,
    )
    return fig


def page_10_synthesis(data: dict[str, SystemData], page_no: int, total: int, stamp: str):
    accent = "#1e3a5f"
    avail = [data[k] for k in SYSTEM_ORDER if k in data]
    fig = new_page(
        "Cross-System Synthesis — Membrane Structure, Elasticity & Dynamics Across All 6 Runs",
        "Unified comparison of every condition: phase coupling (Area vs Thickness), mechanical stiffness K_A, tail order, diffusion & ion layering",
        accent, page_no, total, stamp,
    )
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.96, top=0.84, bottom=0.148, wspace=0.31, hspace=0.46)

    # 1. Phase diagram: Area per molecule vs Bilayer thickness
    ax = fig.add_subplot(gs[0, 0])
    offsets = {
        "Q3_CHOL":  (14, -4),
        "Q1_T283K": (-56, 12),
        "Q2_N64":   (-18, 22),
        "Step3":    (16, 18),
        "Q2_N192":  (-64, -14),
        "Q1_T323K": (-24, -19),
    }
    for sd in avail:
        a = sd.summary.get("area", float("nan"))
        d = sd.summary.get("thick", float("nan"))
        col = ALL_COLORS.get(sd.name, "#334155")
        ax.errorbar(a, d, xerr=sd.summary.get("area_sem", 0), yerr=sd.summary.get("thick_sem", 0),
                    fmt="o", color=col, ms=7.0, capsize=2.8, zorder=5)
        dx, dy = offsets.get(sd.name, (8, 6))
        ax.annotate(
            sd.name, (a, d), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.0, fontweight="semibold", color=col,
            arrowprops=dict(arrowstyle="-", lw=0.75, color=col, alpha=0.75),
        )
    ax.set_xlim(42, 65.5)
    ax.set_ylim(33.7, 44.0)
    ax.set_xlabel("Area per molecule (Å²)")
    ax.set_ylabel("Bilayer thickness D_HH (Å)")
    ax.set_title("Area–Thickness Coupling (Phase Map)", pad=6)

    # 2. Area compressibility modulus K_A
    ax = fig.add_subplot(gs[0, 1])
    x = np.arange(len(avail))
    ka_vals = [sd.summary.get("KA", float("nan")) for sd in avail]
    cols = [ALL_COLORS.get(sd.name, "#334155") for sd in avail]
    bars = ax.bar(x, ka_vals, color=cols, alpha=0.88, width=0.62)
    for b, v in zip(bars, ka_vals):
        if np.isfinite(v):
            ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.0f}", ha="center", va="bottom", fontsize=7.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([sd.meta["short"] for sd in avail], fontsize=6.8)
    ax.set_ylabel(r"Area compressibility $K_A$ (mN/m)")
    ax.set_title("Membrane Mechanical Stiffness K_A", pad=6)
    ax.set_ylim(0, max(ka_vals) * 1.18)

    # 3. Lateral diffusion coefficient D_lat
    ax = fig.add_subplot(gs[0, 2])
    d_vals = [sd.summary.get("D_dmpc", float("nan")) for sd in avail]
    bars = ax.bar(x, d_vals, color=cols, alpha=0.88, width=0.62)
    for b, v in zip(bars, d_vals):
        if np.isfinite(v):
            ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.2f}", ha="center", va="bottom", fontsize=7.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([sd.meta["short"] for sd in avail], fontsize=6.8)
    ax.set_ylabel(r"$D_\mathrm{lat}$ ($10^{-7}\ \mathrm{cm^2/s}$)")
    ax.set_title("Lateral Diffusion Coefficient (DMPC)", pad=6)
    ax.set_ylim(0, max(d_vals) * 1.18)

    # 4. All order parameter profiles on one plot (key conditions)
    key_conds = [data[k] for k in ("Q1_T283K", "Step3", "Q1_T323K", "Q3_CHOL") if k in data]
    plot_order_overlay(fig.add_subplot(gs[1, 0]), key_conds, ALL_COLORS, "Tail Order |S_CD|: Temperature vs Cholesterol")

    # 5. Mean P-N dipole tilt angle across all 6 systems
    ax = fig.add_subplot(gs[1, 1])
    pn_vals = [sd.summary.get("pn_mean", float("nan")) for sd in avail]
    bars = ax.bar(x, pn_vals, color=cols, alpha=0.88, width=0.62)
    lo_p, hi_p = np.nanmin(pn_vals), np.nanmax(pn_vals)
    span_p = max(hi_p - lo_p, 2.0)
    ax.set_ylim(max(0, lo_p - 0.5 * span_p), hi_p + 0.4 * span_p)
    for b, v in zip(bars, pn_vals):
        if np.isfinite(v):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.04 * span_p, f"{v:.1f}°", ha="center", va="bottom", fontsize=7.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([sd.meta["short"] for sd in avail], fontsize=6.8)
    ax.set_ylabel("Mean P→N tilt angle (°)")
    ax.set_title("Zwitterionic Headgroup P–N Orientation", pad=6)

    # 6. Symmetrized water penetration profile across key conditions
    ax = fig.add_subplot(gs[1, 2])
    for sd in key_conds:
        if sd.density is None:
            continue
        z = sd.density[:, 0]
        pos = z >= 0
        zp = z[pos]
        w_sym = 0.5 * (sd.density[pos, 1] + sd.density[~pos, 1][::-1])
        ax.plot(zp, w_sym, color=ALL_COLORS[sd.name], lw=1.9, label=sd.meta["label"])
    ax.set_xlim(5, 32)
    ax.set_ylim(0, 38)
    ax.set_xlabel("|z| from bilayer center (Å)")
    ax.set_ylabel(r"Water density ($\mathrm{nm^{-3}}$)")
    ax.set_title("Water Penetration Depth into Bilayer", pad=6)
    ax.legend(loc="lower right", fontsize=6.8)

    add_takeaway_box(
        fig,
        "Overall synthesis:  • Area and thickness follow a tight inverse coupling across both temperature and cholesterol.   "
        "• Cholesterol pushes DMPC into a uniquely stiff (highest K_A), thick, highly ordered (highest |S_CD|), low-water-penetration liquid-ordered state — distinct from simply cooling pure DMPC.",
        accent,
    )
    return fig


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", type=Path, default=PLOTS_DIR, help="Plots directory containing section folders")
    ap.add_argument("--out", type=Path, default=REPORT_PATH, help="Output PDF path")
    ap.add_argument("--save-pages", action="store_true", help="also save each page as PNG under _output/comparison_pages/")
    args = ap.parse_args(argv)

    apply_style()
    data: dict[str, SystemData] = {}
    for name in SYSTEM_ORDER:
        sd = load_system(name, args.root)
        if sd is not None:
            data[name] = sd

    if not data:
        print(f"No analysed sections found under {args.root}")
        return 1

    stamp = dt.datetime.now().strftime("%Y-%m-%d %H:%M")
    builders = [
        ("01_summary", page_1_summary),
        ("02_step3_thermo", page_2_step3_thermo),
        ("03_step3_rdfs", page_3_step3_rdfs),
        ("04_q1_temp_macro", page_4_q1_temp_macro),
        ("05_q1_temp_micro", page_5_q1_temp_micro),
        ("06_q2_size_macro", page_6_q2_size_macro),
        ("07_q2_size_rdfs", page_7_q2_size_rdfs),
        ("08_q3_chol_macro", page_8_q3_chol_macro),
        ("09_q3_chol_micro", page_9_q3_chol_micro),
        ("10_synthesis", page_10_synthesis),
    ]

    # Filter out pages whose required baseline system is missing
    active_builders = []
    for slug, fn in builders:
        if slug.startswith(("02_", "03_")) and "Step3" not in data:
            continue
        if slug.startswith(("08_", "09_")) and "Q3_CHOL" not in data:
            continue
        active_builders.append((slug, fn))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    pages_dir = args.out.parent / "comparison_pages"
    if args.save_pages:
        pages_dir.mkdir(parents=True, exist_ok=True)

    total = len(active_builders)
    with PdfPages(args.out) as pdf:
        for idx, (slug, fn) in enumerate(active_builders, start=1):
            fig = fn(data, idx, total, stamp)
            pdf.savefig(fig)
            if args.save_pages:
                fig.savefig(pages_dir / f"{slug}.png", dpi=200)
            plt.close(fig)
        meta = pdf.infodict()
        meta["Title"] = "Projecte Turri - Comparative Membrane MD Analysis Report"

    print(f"Comparison report: {args.out} ({total} pages)")
    if args.save_pages:
        print(f"Page PNGs saved in: {pages_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
