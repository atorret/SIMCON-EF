"""Print-style figures for the written report (white background, vector PDF).

Reads the analysis output in Plots/ and writes PDFs to report/figures/.
Run from anywhere:  python report/make_report_figures.py
Plot logic follows Presenatció/figures/make_figures.py, restyled for paper.
"""
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent / "Plots"
OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)

# Okabe-Ito, colourblind safe
BLUE = "#0072B2"   # cold / Na+
GREEN = "#009E73"  # baseline 303 K
VERM = "#D55E00"   # hot / Cl-
PINK = "#CC79A7"   # cholesterol
GREY = "#555555"
LIGHT = "#9A9A9A"
NA, CL = BLUE, VERM

W = 7.0  # inches, matches \textwidth of the A4 report

plt.rcParams.update({
    "font.family": "STIXGeneral",
    "mathtext.fontset": "stix",
    "font.size": 8,
    "axes.titlesize": 8.5,
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "legend.frameon": False,
    "axes.grid": False,
    "grid.color": "#E6E6E6",
    "grid.linewidth": 0.6,
    "savefig.dpi": 300,
})

STEP_NS = 2e-6  # 2 fs time step -> ns per MD step


def load(rel):
    d = np.loadtxt(PLOTS / rel, comments="#")
    if "G(r)/" in rel:
        # Rescale so g(r) ends exactly at 1 (finite-sampling / slab offset)
        d[:, 1] /= d[-1, 1]
    return d


def save(fig, name):
    out = OUT / name
    fig.savefig(out, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", out)


def label(ax, s):
    ax.set_title(s, loc="left")


# Fig 1: energy, temperature, pressure of the baseline (Step3)
def thermo():
    e = load("Step3/Energy.dat")
    t = load("Step3/Temperature.dat")
    p = load("Step3/PresVSPressAvg.dat")
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.15))

    ax[0].plot(e[:, 0] * STEP_NS, e[:, 1] / 1e3, color=GREEN, lw=0.5)
    ax[0].axhline(e[200:, 1].mean() / 1e3, color="k", ls="--", lw=0.8)
    ax[0].set_ylabel(r"Total energy ($10^3$ kcal/mol)")
    label(ax[0], "(a) Energy")

    ax[1].plot(t[:, 0] * STEP_NS, t[:, 1], color=GREEN, lw=0.5)
    ax[1].axhline(303.15, color="k", ls="--", lw=0.8)
    ax[1].set_ylabel("Temperature (K)")
    label(ax[1], "(b) Temperature")

    tp = p[:, 0] * STEP_NS
    cum = np.cumsum(p[:, 2]) / np.arange(1, len(p) + 1)
    ax[2].plot(tp, p[:, 1], color=LIGHT, lw=0.4, label="PRESSURE")
    ax[2].set_ylim(-1100, 1100)
    ax[2].set_ylabel("Instantaneous P (bar)")
    a2 = ax[2].twinx()
    a2.plot(tp, cum, color=VERM, lw=1.6, label="running mean of PRESSAVG")
    a2.axhline(1.01325, color="k", ls="--", lw=0.8)
    a2.set_ylim(-2, 4)
    a2.grid(False)
    a2.spines["right"].set_visible(True)
    a2.spines["right"].set_color(VERM)
    a2.tick_params(axis="y", colors=VERM)
    a2.set_ylabel("Running average (bar)", color=VERM)
    a2.text(9.8, 3.2, f"mean \u2192 {cum[-1]:.1f} bar", ha="right", color=VERM, fontweight="bold",
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
    label(ax[2], "(c) Pressure")
    for a in ax:
        a.set_xlabel("Time (ns)")
    fig.tight_layout(w_pad=1.2)
    save(fig, "fig1_thermo.pdf")
    print(f"  E mean {e[200:, 1].mean():.0f} kcal/mol, std {e[200:, 1].std():.0f}")
    print(f"  T mean {t[200:, 1].mean():.2f} K, std {t[200:, 1].std():.2f}")
    print(f"  P mean {p[:, 1].mean():.2f} bar, std {p[:, 1].std():.0f}, cum {cum[-1]:.2f}")


def peak(d, rmin=0.0):
    m = d[:, 0] >= rmin
    i = np.argmax(np.where(m, d[:, 1], -1))
    return d[i, 0], d[i, 1]


# Fig 2: radial distribution functions of the baseline
def rdfs():
    G = lambda n: load(f"Step3/G(r)/{n}.dat")
    N = lambda n: load(f"Step3/N(r)/{n}.dat")
    fig, ax = plt.subplots(1, 4, figsize=(W, 2.3))

    # (a) water structure
    g, n = G("Ow_Hw"), N("Ow_Hw")
    ax[0].plot(g[:, 0], g[:, 1], color=GREEN, lw=1.3)
    a = ax[0].twinx()
    a.plot(n[:, 0], n[:, 1], color=GREY, ls="--", lw=0.9)
    a.set_ylim(0, 8)
    a.grid(False)
    a.spines["right"].set_visible(True)
    a.set_ylabel(r"$n(r)$", color=GREY)
    a.plot([2.45], [np.interp(2.45, n[:, 0], n[:, 1])], "o", color="k", ms=3)
    a.annotate("1.79", (2.45, 1.79), (3.4, 0.6), fontsize=6.5)
    ax[0].set_xlim(1, 6)
    label(ax[0], r"(a) O$_w$–H$_w$")

    # (b) ion hydration
    for nm, c, lab in [("Ow_Na", NA, r"O$_w$–Na$^+$"), ("Hw_Cl", CL, r"H$_w$–Cl$^-$")]:
        g = G(nm)
        ax[1].plot(g[:, 0], g[:, 1], color=c, lw=1.3, label=lab)
    ax[1].set_xlim(1.5, 6)
    ax[1].legend(loc="center right")
    label(ax[1], "(b) Ion hydration")

    # (c) phosphate, (d) choline
    for axx, att, rep, ttl in [
        (ax[2], ("P_Na", NA, r"P–Na$^+$"), ("P_Cl", CL, r"P–Cl$^-$"), r"(c) Around P$^-$"),
        (ax[3], ("N_Cl", CL, r"N–Cl$^-$"), ("N_Na", NA, r"N–Na$^+$"), r"(d) Around N$^+$"),
    ]:
        for (nm, c, lab), ls in [(att, "-"), (rep, "--")]:
            g = G(nm)
            axx.plot(g[:, 0], g[:, 1], color=c, lw=1.3, ls=ls, label=lab)
        axx.axhline(1, color=GREY, lw=0.6, ls=":")
        axx.set_xlim(2.5, 10)
        axx.set_ylim(0, axx.get_ylim()[1] * 1.3)
        axx.legend(loc="upper right")
        label(axx, ttl)
    ax[0].set_ylabel(r"$g(r)$")
    for a_ in ax:
        a_.set_xlabel(r"$r$ (Å)")
    fig.tight_layout(w_pad=0.8)
    save(fig, "fig2_rdf.pdf")

    for nm, rmin in [("Ow_Hw", 1.0), ("Ow_Na", 1.0), ("Hw_Cl", 1.0), ("P_Na", 2.5),
                     ("P_Cl", 2.5), ("N_Cl", 2.5), ("N_Na", 2.5)]:
        r, gv = peak(G(nm), rmin)
        n = N(nm)
        print(f"  {nm}: first max r={r:.2f} g={gv:.2f}; n(r=3.15)={np.interp(3.15, n[:,0], n[:,1]):.3f}"
              f" n(r=6)={np.interp(6, n[:,0], n[:,1]):.3f}")
    n = N("Ow_Hw")
    print(f"  Ow_Hw n(2.45) = {np.interp(2.45, n[:,0], n[:,1]):.3f}")


# Fig 3: Q1 temperature dependence (values from the comparison summary, block SEM)
Q1 = [
    (r"Area per lipid (Å$^2$)", [58.57, 59.81, 63.05], [0.43, 0.43, 0.27], "{:.1f}"),
    (r"Thickness $D_\mathrm{HH}$ (Å)", [36.05, 36.07, 35.12], [0.17, 0.22, 0.10], "{:.1f}"),
    (r"Tail order $\langle|S_\mathrm{CD}|\rangle$", [0.197, 0.190, 0.162], [0, 0, 0], "{:.3f}"),
    ("H-bonds per water", [2.290, 2.180, 2.085], [0.001, 0.001, 0.001], "{:.2f}"),
    (r"$D_\mathrm{lat}$ ($10^{-7}$ cm$^2$/s)", [0.61, 1.07, 2.45], [0, 0, 0], "{:.2f}"),
]


def q1_temperature():
    T = np.array([283, 303, 323])
    cols = [BLUE, GREEN, VERM]
    fig, ax = plt.subplots(1, 5, figsize=(W, 1.95))
    for a, (ttl, v, e, fmt) in zip(ax, Q1):
        v, e = np.array(v), np.array(e)
        a.plot(T, v, color=LIGHT, lw=1, zorder=1)
        for x, y, err, c in zip(T, v, e, cols):
            a.errorbar(x, y, yerr=err, fmt="o", ms=5, color=c, ecolor="k", elinewidth=0.8,
                       capsize=2, zorder=3)
        span = v.max() - v.min()
        a.set_ylim(v.min() - 0.3 * span, v.max() + 0.6 * span)
        a.set_xlim(272, 334)
        a.set_xticks(T)
        a.set_xlabel("T (K)")
        a.set_title(ttl, fontsize=7.5)
        for x, y, err in zip(T, v, e):
            a.text(x, y + err + 0.13 * span, fmt.format(y), ha="center", va="bottom", fontsize=6.5)
    fig.tight_layout(w_pad=0.6)
    save(fig, "fig3_temperature.pdf")


# Fig 4: Q2 size (noise vs N) and Q3 cholesterol (tail order, water penetration)
def q2_q3():
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.3), gridspec_kw=dict(width_ratios=[0.8, 1, 1]))

    Nl = np.array([64, 128, 192])
    sem = np.array([0.80, 0.43, 0.30])
    area = np.array([59.10, 59.81, 60.66])
    x = np.linspace(55, 205, 100)
    ax[0].plot(x, sem[0] * np.sqrt(Nl[0] / x), color=GREY, ls="--", lw=0.9,
               label=r"$\propto 1/\sqrt{N}$")
    ax[0].plot(Nl, sem, "o-", color=GREEN, ms=5, lw=1.2, label="SEM of area")
    ax[0].set_xticks(Nl)
    ax[0].set_xlim(50, 206)
    ax[0].set_ylim(0, 1.05)
    ax[0].set_xlabel("Number of lipids N")
    ax[0].set_ylabel(r"SEM of area per lipid (Å$^2$)")
    ax[0].legend(loc="lower left")
    label(ax[0], "(a) Q2: size")

    a = load("Step3/Extra/Order_parameter.dat")
    b = load("Q3_CHOL/Extra/Order_parameter.dat")
    ax[1].plot(a[:, 0], a[:, 3], "-o", color=GREEN, ms=3, lw=1.3,
               label=f"pure DMPC (mean {a[:, 3].mean():.2f})")
    ax[1].plot(b[:, 0], b[:, 3], "-o", color=PINK, ms=3, lw=1.3,
               label=f"DMPC + 30% chol. (mean {b[:, 3].mean():.2f})")
    ax[1].fill_between(a[:, 0], a[:, 3], b[:, 3], color=PINK, alpha=0.15, lw=0)
    ax[1].set_ylim(0, 0.56)
    ax[1].set_xticks(range(2, 15, 2))
    ax[1].set_xlabel("Acyl-chain carbon")
    ax[1].set_ylabel(r"$|S_\mathrm{CD}|$")
    ax[1].legend(loc="upper center")
    label(ax[1], "(b) Q3: tail order")

    for rel, c, lab in [("Step3", GREEN, "pure DMPC"), ("Q3_CHOL", PINK, "DMPC + 30% chol.")]:
        d = load(f"{rel}/Extra/Density_profiles.dat")
        z, w = d[:, 0], d[:, 1]
        za = np.abs(z)
        edges = np.unique(np.round(za, 2))
        wf = np.array([w[np.isclose(za, e_)].mean() for e_ in edges])
        ax[2].plot(edges, wf, color=c, lw=1.3, label=lab)
    ax[2].set_xlim(5, 32)
    ax[2].set_xlabel(r"$|z|$ from bilayer centre (Å)")
    ax[2].set_ylabel(r"Water density (nm$^{-3}$)")
    ax[2].legend(loc="upper left")
    label(ax[2], "(c) Q3: water penetration")
    fig.tight_layout(w_pad=1.0)
    save(fig, "fig4_size_chol.pdf")
    print(f"  S_CD mean pure {a[:, 3].mean():.3f}, chol {b[:, 3].mean():.3f}")


if __name__ == "__main__":
    thermo()
    rdfs()
    q1_temperature()
    q2_q3()
