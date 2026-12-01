"""
Checks of analysis/crystal.py (run from PROJECT/simulation:  python checks/check_crystal.py).

1. fcc_sites reproduces the Fortran lattice: same S(k) as sk-lattice.dat (S(G)/N = 1, zero elsewhere)
   and nearest-neighbour distance r_nn = a/sqrt(2).
2. Synthetic crystal, Gaussian displacements with known <u^2> plus a centre-of-mass shift:
   msd_from_sites recovers <u^2>; S(G)/N computed directly (order.rho_k) follows exp(-G^2 <u^2>/3),
   and debye_waller_fit recovers <u^2> with intercept ~0.
3. Synthetic crystal with two atoms exchanged and one vacancy-interstitial pair: site_occupancy counts them.
4. Real heating runs: for T* <= 2.5 every atom is still at its own site, so own-site and nearest-site
   <u^2> agree; at T* = 2.6 and 2.7 atoms have hopped (reported, not a failure).
5. Harmonic lattice dynamics: lj_hessian equals a finite-difference second derivative of the directly
   summed truncated LJ energy; the Einstein limit lies below the full harmonic <u^2>.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / 'analysis'))
import crystal  # noqa: E402
import order    # noqa: E402

rng = np.random.default_rng(2024)
N, SIGMA, RHO, n = 500, 3.405, 1.1, 5
a = (4 / RHO) ** (1 / 3)
L = n * a
ok = True


def check(name, value, target, tol):
    global ok
    good = abs(value - target) <= tol
    ok &= good
    print(f"{'OK ' if good else 'BAD'} {name:55s} {value:.6f}  (target {target:.6f} +- {tol})")


def bragg_families(n, mmax=20):
    """{h^2+k^2+l^2: list of box vectors n*(h,k,l)} for fcc reflections (hkl all odd or all even)."""
    fam = {}
    for m in range(1, mmax + 1):
        v = order.shell_vectors(n * n * m)
        v = v[np.all(v % n == 0, axis=1)] // n if len(v) else v
        v = v[[len(set(np.abs(x) % 2)) == 1 for x in v]]
        if len(v):
            fam[m] = v * n
    return fam


s = crystal.fcc_sites(n, a)
fam = bragg_families(n)
print('families h2+k2+l2:', {m: len(v) for m, v in fam.items()})

# 1. lattice
check('number of sites', len(s), N, 0)
d = s[:, None] - s[None]
d -= L * np.round(d / L)
dist = np.linalg.norm(d, axis=2)
check('r_nn = a/sqrt(2)', dist[dist > 0].min(), a / np.sqrt(2), 1e-12)
for m, v in fam.items():
    check(f'perfect lattice S(G)/N, h2+k2+l2 = {m}', np.mean(np.abs(order.rho_k(s, L, v)) ** 2) / N ** 2, 1.0, 1e-12)
check('perfect lattice S(k) off-Bragg, n = (1,2,3)', abs(order.rho_k(s, L, [[1, 2, 3]])[0]) ** 2 / N, 0.0, 1e-20)

# 2. synthetic thermal crystal: <u^2> = 0.02 (3D), plus COM shift
u2 = 0.02
G, Sg = [], []
msds = []
for _ in range(20):                                   # 20 snapshots (S(G) of one snapshot is noisy at large G)
    u = rng.normal(scale=np.sqrt(u2 / 3), size=(N, 3))
    r = (s + u + np.array([0.6, -0.3, 0.45])) % L
    msds.append(crystal.msd_from_sites(r, s, L)[0])
    for m, v in fam.items():
        G.append(2 * np.pi / L * np.sqrt((v[0] ** 2).sum()))
        Sg.append(np.mean(np.abs(order.rho_k(r, L, v)) ** 2) / N ** 2)
check('msd_from_sites recovers <u^2> (COM shift removed)', np.mean(msds), u2 * (1 - 1 / N), 0.0006)
G, Sg = np.array(G), np.array(Sg)
Gu = np.unique(np.round(G, 9))
Smean = np.array([Sg[np.isclose(G, g)].mean() for g in Gu])
fit_u2, fit_err, c, c_err = crystal.debye_waller_fit(Gu, Smean)
check('Debye-Waller fit <u^2>', fit_u2, u2, 0.001)
check('Debye-Waller fit intercept (expected ~0)', c, 0.0, 0.01)

# 3. synthetic defects: swap atoms 0 and 1 (2 hops, lattice intact); put atom 2 next to site 1
#    (3rd hop: site 2 becomes empty, site 1 doubly occupied). Common COM shift added to all atoms.
u = rng.normal(scale=np.sqrt(0.005 / 3), size=(N, 3))
r = s + u + np.array([0.3, 0.2, -0.1])
r[[0, 1]] = r[[1, 0]]                                  # exchange: 2 hops, no defect
r[2] = s[1] + np.array([0.05, 0.0, 0.0]) + np.array([0.3, 0.2, -0.1])   # atom 2 onto site 1: site 2 empty, site 1 double
occ = crystal.site_occupancy(r % L, s, L)
print(f"    synthetic: {occ}")
check('synthetic: hops (2 exchanged + 1 moved)', occ['hops'], 3, 0)
check('synthetic: empty sites', occ['empty'], 1, 0)
check('synthetic: doubly occupied sites', occ['double'], 1, 0)

# 4. real heating runs
for T in ['0.50', '1.00', '2.00', '2.50', '2.60', '2.70']:
    r, LL = order.read_newconf(HERE / 'runs' / 'heat' / f'T{T}' / 'newconf.data', N, SIGMA)
    msd, com, umax = crystal.msd_from_sites(r, s, LL)
    occ = crystal.site_occupancy(r, s, LL)
    print(f"    heat T*={T}: <u^2> own site {msd:.4f}, nearest site {occ['u2']:.4f}, COM drift {np.round(com, 3)}, "
          f"hops {occ['hops']}, empty {occ['empty']}, double {occ['double']}")
    if float(T) <= 2.5:
        check(f'heat T*={T}: no atom left its site', occ['hops'] + occ['empty'] + occ['double'], 0, 0)
        check(f'heat T*={T}: own-site <u^2> = nearest-site <u^2>', msd, occ['u2'], 1e-9)

# 5. Hessian vs finite differences of the directly summed energy (a few entries, perfect lattice)
rc = min(5.0, L / 2)


def energy(x):
    dd = x[:, None] - x[None]
    dd -= L * np.round(dd / L)
    rr = np.linalg.norm(dd, axis=2)[np.triu_indices(len(x), 1)]
    rr = rr[rr < rc]
    return np.sum(4 * (rr ** -12 - rr ** -6))


H = crystal.lj_hessian(s, L, rc)
h = 1e-4
for (i, al, j, be) in [(0, 0, 0, 0), (0, 0, 1, 0), (0, 1, 1, 2), (7, 2, 3, 2), (10, 0, 499, 1)]:
    def E(di, dj):
        x = s.copy()
        x[i, al] += di
        x[j, be] += dj
        return energy(x)
    if (i, al) == (j, be):
        fd = (E(h, 0) - 2 * E(0, 0) + E(-h, 0)) / (h * h)
    else:
        fd = (E(h, h) - E(h, -h) - E(-h, h) + E(-h, -h)) / (4 * h * h)
    check(f'Hessian H[{i},{al};{j},{be}] vs finite difference', H[3 * i + al, 3 * j + be], fd, 2e-4 * max(1, abs(fd)))
u2T, w = crystal.harmonic_u2_over_T(s, L, rc)
einstein = 3 / (np.trace(H) / (3 * N))
print(f"    harmonic <u^2>/T = {u2T:.5f}, Einstein = {einstein:.5f}, lowest nonzero eigenvalue {w[3]:.4f}")
check('Einstein <u^2>/T below full harmonic (Jensen: <1/w2> >= 1/<w2>)', min(einstein, u2T), einstein, 0)

print('\nALL CHECKS PASSED' if ok else '\nSOME CHECKS FAILED')
sys.exit(0 if ok else 1)
