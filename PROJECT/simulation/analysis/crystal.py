"""
Crystal analysis for the heating runs (crystal aligned with the box, atoms keep their lattice site).

fcc_sites(n, a)          : the sites of mcsolid.f90 fcc_lattice, same order (ix, iy, iz, basis).
msd_from_sites(r, s, L)  : <u^2> = mean |u_i - <u>|^2 with u_i = minimum image (r_i - s_i), own site i.
                           The mean <u> is removed: MC moves let the centre of mass wander (random walk,
                           ~0.1-1 sigma over a run), which is not a vibration.
site_occupancy(r, s, L)  : same, but each atom measured from its NEAREST site (after removing the COM drift).
                           Valid also when atoms have exchanged sites (seen at T* >= 2.6); also counts
                           hops (atoms not at their own site) and defects (empty / doubly occupied sites).
debye_waller_fit(G, S)   : fit ln(S(G)/N) = c - G^2 <u^2>/3 on the Bragg families.
                           For harmonic (Gaussian) vibrations S(G)/N = |<exp(iG.u)>|^2 = exp(-G^2 <u^2>/3),
                           <u^2> = 3D mean square displacement, so the intercept c should be ~0.
"""
import numpy as np

BASIS = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])


def fcc_sites(n, a):
    cells = np.array([[ix, iy, iz] for ix in range(n) for iy in range(n) for iz in range(n)], float)
    return ((cells[:, None, :] + BASIS[None]) * a).reshape(-1, 3)


def msd_from_sites(r, sites, L):
    u = r - sites
    u -= L * np.round(u / L)
    com = u.mean(0)
    du = u - com
    umax = np.sqrt((du ** 2).sum(1)).max()
    return float((du ** 2).sum(1).mean()), com, umax


def site_occupancy(r, sites, L, iterations=5):
    """COM drift is re-estimated from the nearest-site displacements (the own-site estimate is biased
    when atoms have hopped), iterating until the assignment is stable."""
    _, com, _ = msd_from_sites(r, sites, L)
    for _ in range(iterations):
        d = (r - com)[:, None, :] - sites[None, :, :]
        d -= L * np.round(d / L)
        dist = np.linalg.norm(d, axis=2)
        near = dist.argmin(1)
        shift = d[np.arange(len(r)), near].mean(0)
        com = com + shift
        if np.abs(shift).max() < 1e-10:
            break
    else:
        raise RuntimeError(f"nearest-site COM did not converge (last shift {shift})")
    occ = np.bincount(near, minlength=len(sites))
    return dict(u2=float((dist.min(1) ** 2).mean()), hops=int((near != np.arange(len(r))).sum()),
                empty=int((occ == 0).sum()), double=int((occ > 1).sum()))


def debye_waller_fit(G, S, err=None):
    """Weighted straight-line fit of ln S vs G^2. Returns (<u^2>, its error, intercept c, its error)."""
    G, S = np.asarray(G, float), np.asarray(S, float)
    y = np.log(S)
    w = None if err is None else 1.0 / (np.asarray(err, float) / S) ** 2      # sigma(ln S) = err / S
    (slope, c), cov = np.polyfit(G ** 2, y, 1, w=None if w is None else np.sqrt(w), cov='unscaled' if w is not None else True)
    return -3 * slope, 3 * np.sqrt(cov[0, 0]), c, np.sqrt(cov[1, 1])


def lj_hessian(sites, L, rc):
    """Force-constant matrix d2U/dx_ia dx_jb (3N x 3N) of the truncated LJ crystal (eps = sigma = 1)."""
    N = len(sites)
    d = sites[:, None] - sites[None]
    d -= L * np.round(d / L)
    r = np.linalg.norm(d, axis=2)
    m = (r > 0) & (r < rc)
    rs = np.where(m, r, 1.0)
    p1 = np.where(m, 4 * (-12 * rs ** -13 + 6 * rs ** -7), 0)        # phi'(r)
    p2 = np.where(m, 4 * (156 * rs ** -14 - 42 * rs ** -8), 0)       # phi''(r)
    e = d / rs[..., None]
    ee = e[..., :, None] * e[..., None, :]
    blk = -(p2[..., None, None] * ee + (p1 / rs)[..., None, None] * (np.eye(3) - ee))   # i != j blocks
    blk[~m] = 0
    H = blk.transpose(0, 2, 1, 3).copy()
    for i in range(N):
        H[i, :, i, :] = -blk[i].sum(0)                                 # translation invariance
    return H.reshape(3 * N, 3 * N)


def harmonic_u2_over_T(sites, L, rc):
    """Classical harmonic <u^2>/T (3D, per atom, centre of mass removed) = (1/N) sum_{3N-3 modes} 1/lambda.
    Returns (u2/T, eigenvalues). Fails if the lattice is not mechanically stable."""
    w = np.linalg.eigvalsh(lj_hessian(sites, L, rc))
    if np.abs(w[:3]).max() > 1e-8 or w[3] <= 1e-8:
        raise RuntimeError(f"expected exactly 3 zero (translation) modes, got lowest eigenvalues {w[:5]}")
    return float(np.sum(1 / w[3:]) / len(sites)), w
