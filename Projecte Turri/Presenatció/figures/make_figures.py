"""Figures for the 10-minute presentation (refined dark deck palette).

Reads the real analysis output in Plots/ and writes transparent PNGs next to this file.
Run from anywhere:  python Presenatció/figures/make_figures.py

Colour roles (same as project/deck.css of the slides):
  BASE  muted teal   baseline system
  RUST  burnt orange perturbation / highlighted finding
  NA / CL            sodium vs chloride, always the same pair
  ICE   ice blue     cold (Q1 only)
The speed-up chart of slide 7 is drawn natively in the slide, not here.
"""
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent.parent / "Plots"

BG = "#111518"
PANEL = "#1A2125"
TEXT = "#E8EDEF"
SOFT = "#B4C0C5"
MUTED = "#7E8C92"
GRID = "#2B353A"
ICE = "#56CFE1"
BASE = "#6FA8A0"
RUST = "#E07B39"
NA = "#7FA7F0"
CL = "#E5667F"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
    "font.size": 15,
    "text.color": TEXT,
    "axes.labelcolor": SOFT,
    "axes.edgecolor": GRID,
    "xtick.color": SOFT,
    "ytick.color": SOFT,
    "axes.grid": False,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "axes.facecolor": "none",
    "figure.facecolor": "none",
    "savefig.facecolor": "none",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
})


def load(rel):
    d = np.loadtxt(PLOTS / rel, comments="#")
    if "G(r)/" in rel:
        # Rescale so g(r) plateaus at 1 (slab geometry: the box-volume bulk density
        # is not the local one). Normalise by the mean of the 8-10 A tail, not by the
        # single noisy last bin, and drop the half-empty edge bin beyond 10 A.
        d = d[d[:, 0] <= 10.0]
        tail = d[d[:, 0] >= 8.0, 1].mean()
        d[:, 1] /= tail
    return d


def save(fig, name, tight=True):
    out = HERE / name
    if tight:
        fig.savefig(out, dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.08)
    else:
        fig.savefig(out, dpi=200, transparent=True)
    plt.close(fig)
    print("wrote", out)


# 1. Pressure: instantaneous vs cumulative average (Step3, 10 ns)
def pressure():
    # All frames, as in report/make_report_figures.py. At step 0 PRESSAVG averages a single
    # step (136 bar), so the cumulative average starts high and takes ~2 ns to settle.
    d = load("Step3/PresVSPressAvg.dat")
    p = d[:, 1]
    t = d[:, 0] * 2e-6  # steps x 2 fs -> ns; one frame every 5 ps
    # NAMD PRESSAVG averages every step of each 2500-step window; its running mean
    # is the cumulative average (same method as Plots/make_comparison_report.py)
    cum = np.cumsum(d[:, 2]) / np.arange(1, len(p) + 1)
    fig, ax = plt.subplots(figsize=(9.6, 5.4))
    ax.plot(t, p, color=MUTED, lw=0.5, alpha=0.45, label="instantaneous P")
    ax.set_ylabel("Instantaneous pressure (bar)")
    ax.set_xlabel("Time (ns)")
    ax.set_ylim(-1100, 1100)
    ax.grid(axis="y")
    ax2 = ax.twinx()
    ax2.plot(t, cum, color=RUST, lw=3, label="cumulative average")
    ax2.axhline(1.01325, color=TEXT, ls="--", lw=1.2)
    ax2.set_ylim(-2.5, 4.5)  # 1 bar sits level with 0 on the left axis
    ax2.set_ylabel("Cumulative average (bar)", color=RUST)
    ax2.tick_params(axis="y", colors=RUST)
    ax2.spines["right"].set_visible(True)
    ax2.spines["right"].set_color(RUST)
    ax2.text(9.9, 2.05, f"→ {cum[-1]:.1f} bar  (target 1 atm)", ha="right",
             color=RUST, fontsize=16, fontweight="bold")
    ax.text(9.9, -1040, rf"instantaneous $\sigma \approx$ {p.std():.0f} bar", ha="right",
            color=SOFT, fontsize=15)
    save(fig, "pressure.png")
    print(f"  P mean {p.mean():.2f} bar, std {p.std():.0f} bar, final cum {cum[-1]:.2f}")


# 2. g(r): electrostatic selectivity at the phosphate (P-) and choline (N+)
#    Colour = ion species, line style = attracted (solid) / repelled (dashed)
def gr_selectivity():
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.2), sharey=False)
    pairs = [
        (axes[0], "P_Na", NA, r"P – Na$^+$  (attracted)", "P_Cl", CL, r"P – Cl$^-$  (repelled)",
         r"Phosphate  P$^-$", (4.15, 3.75)),
        (axes[1], "N_Cl", CL, r"N – Cl$^-$  (attracted)", "N_Na", NA, r"N – Na$^+$  (repelled)",
         r"Choline  N$^+$", (2.75, 1.75)),
    ]
    for ax, a, ca, la, b, cb, lb, title, txt in pairs:
        da = load(f"Step3/G(r)/{a}.dat")
        db = load(f"Step3/G(r)/{b}.dat")
        ax.plot(da[:, 0], da[:, 1], color=ca, lw=3, label=la)
        ax.fill_between(da[:, 0], da[:, 1], color=ca, alpha=0.13)
        ax.plot(db[:, 0], db[:, 1], color=cb, lw=2.6, ls="--", label=lb)
        ax.axhline(1, color=MUTED, lw=1, ls=":")
        ax.set_xlim(2.5, 10)
        ax.set_xticks(range(3, 11))
        top = max(da[:, 1].max(), db[:, 1].max())
        ax.set_ylim(0, top * 1.18)
        ax.set_xlabel(r"$r$ (Å)")
        ax.set_title(title, color=TEXT, fontsize=18, loc="left", fontweight="bold", pad=14)
        ax.legend(loc="upper right", fontsize=14, labelcolor=TEXT)
        i = np.argmax(da[:, 1])
        ax.annotate(f"{da[i, 0]:.2f} Å", xy=(da[i, 0], da[i, 1]), xytext=txt,
                    color=ca, fontsize=15, fontweight="bold", ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", color=ca, lw=1.3,
                                    shrinkA=4, shrinkB=4))
        print(f"  {a} first peak at {da[i, 0]:.2f} A, g={da[i, 1]:.2f}")
    axes[0].set_ylabel(r"$g(r)$")
    fig.tight_layout(w_pad=3)
    save(fig, "gr_selectivity.png")


# 2b. 1 ns against 10 ns (baseline). data_1ns/ holds run_analysis_fast.py --base-only
#     (first ns only); data_1ns/contacts_per_ns.dat holds Na+-phosphate contacts per ns
#     window, from cumulative --max-parts runs (128 P x N_PNa(4.2 A), per frame).
def convergence_1ns():
    area = load("Step3/Area_per_lipid.dat")
    t = area[:, 0] * 2e-6                     # steps x 2 fs -> ns
    a = area[:, 1]
    first = t <= 1.0
    # same statistics as the report: skip the first 10 % of each run
    m1, m10 = a[(t > 0.1) & first].mean(), a[t > 1.0].mean()
    fig, ax1 = plt.subplots(1, 1, figsize=(9.0, 5.4))
    ax1.axvspan(0, 1, color=RUST, alpha=0.16, lw=0)
    ax1.plot(t, a, color=BASE, lw=1.1, alpha=0.9)
    ax1.plot(t[first], a[first], color=RUST, lw=1.6)
    ax1.hlines(m1, 0, 1, color=RUST, lw=3)
    ax1.hlines(m10, 1, 10, color=TEXT, lw=2, ls="--")
    ax1.text(0.12, 63.55, f"first 1 ns: {m1:.1f} Å², narrow", color=RUST, fontsize=14, fontweight="bold")
    ax1.text(9.9, 56.55, f"10 ns: {m10:.1f} Å², wider swings", color=TEXT, fontsize=14, ha="right")
    ax1.set_xlim(0, 10)
    ax1.set_ylim(56.2, 64.2)
    ax1.set_yticks(range(57, 64, 2))
    ax1.set_ylabel("Area per lipid (Å²)")
    ax1.set_xticks(range(0, 11, 2))
    ax1.set_xlabel("Simulated time (ns)")
    fig.tight_layout()
    save(fig, "convergence_1ns.png")
    print(f"  area 1 ns {m1:.2f}, 10 ns {m10:.2f}")


def hbonds_from_gr(system, rmin=2.45):
    """H-bonds per water = 2 N(rmin): accepted bonds from the O-H integral, plus as many donated.

    Same method as report/make_report_figures.py (VMD's own count misses bent and periodic bonds).
    """
    n = load(f"{system}/N(r)/Ow_Hw.dat")
    return 2 * np.interp(rmin, n[:, 0], n[:, 1])


# 3. Q1 temperature: four observables at 283 / 303 / 323 K, dot-and-whisker
def q1_temperature():
    T = np.array([283, 303, 323])
    data = [
        (r"Area per lipid (Å$^2$)", [58.57, 59.81, 63.05], [0.43, 0.43, 0.27], "{:.1f}"),
        (r"Thickness $D_{\mathrm{HH}}$ (Å)", [36.05, 36.07, 35.12], [0.17, 0.22, 0.10], "{:.1f}"),
        (r"Tail order $\langle |S_{\mathrm{CD}}| \rangle$", [0.197, 0.190, 0.162], [0, 0, 0], "{:.3f}"),
        ("H-bonds per water", [hbonds_from_gr(s) for s in ("Q1_T283K", "Step3", "Q1_T323K")],
         [0, 0, 0], "{:.2f}"),
    ]
    colors = [ICE, BASE, RUST]
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 4.6))
    for ax, (title, v, e, fmt) in zip(axes, data):
        v = np.array(v)
        e = np.array(e)
        ax.plot(T, v, color=MUTED, lw=1.6, zorder=1)
        for x, y, err, c in zip(T, v, e, colors):
            ax.errorbar(x, y, yerr=err, fmt="o", ms=12, color=c, ecolor=TEXT,
                        elinewidth=1.4, capsize=5, zorder=3)
        span = v.max() - v.min()
        ax.set_ylim(v.min() - span * 0.45, v.max() + span * 0.55)
        ax.set_xlim(272, 334)
        ax.set_xticks(T, [f"{t} K" for t in T])
        ax.tick_params(axis="x", labelsize=14, colors=TEXT, length=0)
        ax.set_title(title, color=TEXT, fontsize=16, loc="left", pad=12)
        for x, y, err in zip(T, v, e):
            ax.text(x, y + err + span * 0.12, fmt.format(y), ha="center",
                    color=TEXT, fontsize=13)
    fig.tight_layout(w_pad=2.6)
    save(fig, "q1_temperature.png")


# 4. Q3 cholesterol: S_CD profile along the acyl chain, as two stacked layers
#    (base: axes + pure DMPC; chol: cholesterol curve + gap) so the slide can reveal
#    the cholesterol on a click. Fixed layout, no tight bbox: the PNGs align exactly.
def q3_order():
    a = load("Step3/Extra/Order_parameter.dat")
    b = load("Q3_CHOL/Extra/Order_parameter.dat")
    size = (9.0, 5.6)
    box = dict(left=0.115, right=0.985, bottom=0.145, top=0.975)

    def frame():
        fig, ax = plt.subplots(figsize=size)
        fig.subplots_adjust(**box)
        ax.set_xlim(1.4, 14.6)
        ax.set_ylim(0, 0.42)
        return fig, ax

    fig, ax = frame()
    ax.grid(axis="y")
    ax.plot(a[:, 0], a[:, 3], "-o", color=BASE, lw=3, ms=7)
    ax.text(3.2, 0.135, f"Pure DMPC  (mean {a[:, 3].mean():.2f})",
            color=BASE, fontsize=15, fontweight="bold")
    ax.set_xlabel(r"Acyl-chain carbon (C2 → C14, head → tail end)")
    ax.set_ylabel(r"Order parameter $|S_{\mathrm{CD}}|$")
    ax.set_xticks(range(2, 15, 2))
    save(fig, "q3_order_base.png", tight=False)

    fig, ax = frame()
    ax.axis("off")
    ax.fill_between(a[:, 0], a[:, 3], b[:, 3], color=RUST, alpha=0.14, lw=0)
    ax.plot(b[:, 0], b[:, 3], "-o", color=RUST, lw=3, ms=7)
    ax.text(2.6, 0.395, f"DMPC + 30 % cholesterol  (mean {b[:, 3].mean():.2f})",
            color=RUST, fontsize=15, fontweight="bold")
    save(fig, "q3_order_chol.png", tight=False)


# 6. The two molecules we simulate, drawn from real CHARMM-GUI coordinates
CHARMM_CHOL = HERE.parent.parent / "charmm-Colesterol" / "charmm-gui-9603894252" / "step5_assembly.pdb"
EL_COL = {"C": "#9AA6AB", "H": "#D5DCDF", "O": "#E8604C", "N": "#7FA7F0", "P": "#F2B84B"}
EL_R = {"C": 0.42, "H": 0.22, "O": 0.46, "N": 0.48, "P": 0.58}


def _residue(pdb, resname, resid):
    atoms = []
    for line in open(pdb):
        if line.startswith(("ATOM", "HETATM")) and line[17:21].strip() == resname \
                and int(line[22:26]) == resid and line[72:76].strip() == "MEMB":
            name = line[12:16].strip()
            atoms.append((name, name[0], np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return atoms


def _rot_z(xyz, ang):
    c, s = np.cos(ang), np.sin(ang)
    return xyz @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]).T


def _draw_molecule(ax, atoms, dx, tint=None):
    """Ball-and-stick, orthographic x-z view, painter's algorithm on y (depth)."""
    names = [a[0] for a in atoms]
    el = [a[1] for a in atoms]
    xyz = np.array([a[2] for a in atoms])
    n = len(atoms)
    items = []  # (depth, kind, data)
    for i in range(n):
        for j in range(i + 1, n):
            if "H" in (el[i], el[j]):
                cut = 1.25
            else:
                cut = 1.75
            if np.linalg.norm(xyz[i] - xyz[j]) < cut:
                items.append(((xyz[i, 1] + xyz[j, 1]) / 2 + 0.01, "b", (i, j)))
    for i in range(n):
        items.append((xyz[i, 1], "a", i))
    ymin, ymax = xyz[:, 1].min(), xyz[:, 1].max()
    for depth, kind, data in sorted(items, key=lambda t: -t[0]):  # far (large y) first
        shade = 0.55 + 0.45 * (ymax - depth) / max(ymax - ymin, 1e-6)
        if kind == "b":
            i, j = data
            m = (xyz[i] + xyz[j]) / 2
            for k, end in ((i, m), (j, m)):
                col = np.array(matplotlib.colors.to_rgb(tint if (tint and el[k] == "C") else EL_COL[el[k]])) * shade
                lw = 2.2 if "H" in (el[i], el[j]) else 4.2
                ax.plot([xyz[k, 0] + dx, end[0] + dx], [xyz[k, 2], end[2]], color=col, lw=lw,
                        solid_capstyle="round", zorder=2)
        else:
            i = data
            col = np.array(matplotlib.colors.to_rgb(tint if (tint and el[i] == "C") else EL_COL[el[i]])) * shade
            ax.add_patch(plt.Circle((xyz[i, 0] + dx, xyz[i, 2]), EL_R[el[i]], color=col, zorder=2, lw=0))
    return {nm: xyz[k] + np.array([dx, 0, 0]) for k, nm in enumerate(names)}


def _bracket(ax, x, z0, z1, side, label, sub, color):
    tick = 0.6 if side == "left" else -0.6
    ax.plot([x + tick, x, x, x + tick], [z0, z0, z1, z1], color=color, lw=2.2, solid_capstyle="round")
    ha = "right" if side == "left" else "left"
    tx = x - 0.8 if side == "left" else x + 0.8
    zm = (z0 + z1) / 2
    if sub:
        ax.text(tx, zm + 0.25, label, ha=ha, va="bottom", color=color, fontsize=19, fontweight="bold")
        ax.text(tx, zm - 0.15, sub, ha=ha, va="top", color=SOFT, fontsize=15, linespacing=1.3)
    else:
        ax.text(tx, zm, label, ha=ha, va="center", color=color, fontsize=19, fontweight="bold")


def _oriented():
    """One DMPC and one cholesterol from the cholesterol system, membrane normal = z."""
    dmpc = _residue(CHARMM_CHOL, "DMPC", 54)   # upright head group, extended tails
    chol = _residue(CHARMM_CHOL, "CHL1", 26)

    # DMPC: put the two tails side by side in the picture plane
    d = {a[0]: a[2] for a in dmpc}
    t1 = np.mean([d[f"C2{i}"] for i in range(2, 15)], axis=0)
    t2 = np.mean([d[f"C3{i}"] for i in range(2, 15)], axis=0)
    v = t2 - t1
    ang = -np.arctan2(v[1], v[0])
    cen = np.mean([a[2] for a in dmpc], axis=0) * np.array([1, 1, 0])
    dmpc = [(a[0], a[1], _rot_z(a[2] - cen, ang)) for a in dmpc]

    # Cholesterol: show the flat ring system face on (ring-plane normal along the view axis y)
    ring = np.array([a[2] for a in chol if a[0] in {f"C{i}" for i in range(1, 18)}])
    rc = ring - ring.mean(0)
    _, vec = np.linalg.eigh(rc.T @ rc)
    nrm = vec[:, 0]
    ang = -np.arctan2(nrm[1], nrm[0]) + np.pi / 2
    cen = np.mean([a[2] for a in chol], axis=0) * np.array([1, 1, 0])
    chol = [(a[0], a[1], _rot_z(a[2] - cen, ang)) for a in chol]
    return dmpc, chol


def _dmpc_brackets(ax, pd, xl, sub_tails=True):
    zof = lambda names: [pd[n][2] for n in names]
    chol_z = zof(["N", "C11", "C12", "C13", "C14", "C15"])
    phos_z = zof(["P", "O11", "O12", "O13", "O14"])
    glyc_z = zof(["C1", "C2", "C3", "O21", "O31", "C21", "C31", "O22", "O32"])
    tail_z = zof([f"C2{i}" for i in range(2, 15)] + [f"C3{i}" for i in range(2, 15)])
    g = 0.2  # gap between brackets
    b0 = max(chol_z) + 0.5
    b1 = (pd["N"][2] + pd["P"][2]) / 2
    b2 = (min(phos_z) + max(glyc_z)) / 2
    b3 = (min(glyc_z) + max(tail_z)) / 2
    b4 = min(tail_z) - 0.5
    _bracket(ax, xl, b1 + g, b0, "left", "Choline (+)", "", NA)
    _bracket(ax, xl, b2 + g, b1 - g, "left", "Phosphate (−)", "", RUST)
    _bracket(ax, xl, b3 + g, b2 - g, "left", "Glycerol + esters", "", SOFT)
    _bracket(ax, xl, b4, b3 - g, "left", "2 × C14 tails",
             "saturated, flexible,\nwater-repelling" if sub_tails else "", BASE)


def _chol_brackets(ax, pc, xr):
    zof = lambda names: [pc[n][2] for n in names]
    oh = pc["O3"][2]
    ring_z = zof([f"C{i}" for i in range(1, 20)])
    ctail_z = zof([f"C{i}" for i in range(20, 28)])
    _bracket(ax, xr, oh - 0.7, oh + 0.7, "right", "OH", "tiny polar head", "#E8604C")
    _bracket(ax, xr, min(ring_z) - 0.2, max(ring_z) + 0.2, "right", "4 fused rings", "flat and rigid", RUST)
    _bracket(ax, xr, min(ctail_z) - 0.5, max(ctail_z) + 0.2, "right", "Short tail", "flexible", SOFT)


def molecules():
    """Slide 2: DMPC alone. Q3 slide: DMPC next to cholesterol, same scale and height."""
    dmpc, chol = _oriented()

    # --- DMPC alone (goals slide)
    fig, ax = plt.subplots(figsize=(7.2, 8.4))
    ax.set_aspect("equal")
    ax.axis("off")
    pd = _draw_molecule(ax, dmpc, 0.0)
    xs = np.array([p[0] for p in pd.values()])
    zs = np.array([p[2] for p in pd.values()])
    ax.axhline(0, color=MUTED, lw=1.4, ls=(0, (5, 5)), zorder=0)
    ax.text(xs.max() + 4.5, 0.35, "bilayer\ncentre", color=MUTED, fontsize=14, ha="right", va="bottom")
    _dmpc_brackets(ax, pd, xs.min() - 1.6)
    top = zs.max() + 2.2
    ax.text(xs.mean(), top, "DMPC", ha="center", va="bottom", color=TEXT, fontsize=26, fontweight="bold")
    ax.text(xs.mean(), top - 0.4, "C₃₆H₇₂NO₈P · 118 atoms", ha="center", va="top", color=MUTED, fontsize=14)
    ax.plot([xs.max() - 5.5, xs.max() + 4.5], [-2.2, -2.2], color=SOFT, lw=2.5, solid_capstyle="butt")
    ax.text(xs.max() - 0.5, -2.6, "1 nm", ha="center", va="top", color=SOFT, fontsize=14)
    ax.set_xlim(xs.min() - 15.5, xs.max() + 5)
    ax.set_ylim(-4.2, top + 3.0)
    save(fig, "molecule_dmpc.png")

    # --- DMPC next to cholesterol (Q3 slide): only cholesterol is labelled, in large type
    fig, ax = plt.subplots(figsize=(9.0, 5.6))
    ax.set_aspect("equal")
    ax.axis("off")
    DX_C = 15.0
    pd = _draw_molecule(ax, dmpc, 0.0)
    pc = _draw_molecule(ax, chol, DX_C, tint="#D99A6C")
    xs_d = np.array([p[0] for p in pd.values()])
    xs_c = np.array([p[0] for p in pc.values()])
    zs = np.array([p[2] for p in list(pd.values()) + list(pc.values())])
    ax.axhline(0, color=MUTED, lw=1.4, ls=(0, (5, 5)), zorder=0)
    _chol_brackets(ax, pc, xs_c.max() + 1.6)
    top = zs.max() + 1.6
    ax.text(xs_d.mean(), top, "DMPC", ha="center", va="bottom", color=TEXT, fontsize=22, fontweight="bold")
    ax.text(xs_c.mean(), top, "Cholesterol", ha="center", va="bottom", color=RUST, fontsize=22, fontweight="bold")
    ax.set_xlim(xs_d.min() - 1.5, xs_c.max() + 17)
    ax.set_ylim(-4.6, top + 3.4)
    save(fig, "molecules_q3.png")


if __name__ == "__main__":
    pressure()
    gr_selectivity()
    convergence_1ns()
    q1_temperature()
    q3_order()
    molecules()
