"""
Orientation-independent order measures from a final configuration (newconf.data).

Why: the Fortran order parameter Phi uses only the 4 box-aligned (111) Bragg vectors
G = 5(+-1, 1, 1) * 2pi/L. A crystal that grows rotated in the box (seen in the cooling
chain: Bragg peak at n = (1, 5, 7)) is invisible to it. Two measures that do not depend on
the orientation:

  phi_max : max over the whole |n|^2 = 75 shell (= |G111|^2 in box units) of |rho(k)|/N.
            Same units as Phi: 1 for a perfect crystal, ~0.08 for an N = 500 liquid
            (maximum of 28 Rayleigh-distributed values).
  Q6      : global Steinhardt bond-orientational order, neighbours r* < RC_Q6.
            0.5745 for perfect fcc, ~0.03 for an N = 500 liquid.

phi_box (the Fortran Phi recomputed) is kept to cross-check the reader against the Fortran output.
"""
from pathlib import Path

import numpy as np
from scipy.special import sph_harm_y

RC_Q6 = 1.40    # sigma; first minimum of g(r) is 1.32 (crystal T*=0.5) ... 1.43 (liquid), fixed for all runs


def read_newconf(path, natoms, sigma):
    """newconf.data: natoms lines 'x y z' in Angstrom, then the box length in Angstrom. Returns r (sigma), L (sigma)."""
    lines = [x for x in Path(path).read_text().splitlines() if x.strip()]
    if len(lines) != natoms + 1:
        raise ValueError(f"{path}: {len(lines)} lines, expected {natoms + 1}")
    num = lambda s: float(s.replace('D', 'E').replace('d', 'e'))
    r = np.array([[num(v) for v in x.split()] for x in lines[:-1]])
    if r.shape != (natoms, 3):
        raise ValueError(f"{path}: coordinates have shape {r.shape}")
    return r / sigma, num(lines[-1].split()[0]) / sigma


def rho_k(r, L, nvecs):
    """Collective density rho(k) = sum_j exp(i k.r_j) for integer box vectors n (k = 2pi n / L)."""
    return np.exp(1j * (2 * np.pi / L) * (r @ np.asarray(nvecs, float).T)).sum(axis=0)


def shell_vectors(n2):
    """Integer vectors with n.n = n2, one of each +-n pair (rho(-k) = conj rho(k))."""
    m = int(np.ceil(np.sqrt(n2)))
    g = np.arange(-m, m + 1)
    v = np.array(np.meshgrid(g, g, g, indexing='ij')).reshape(3, -1).T
    v = v[(v ** 2).sum(1) == n2]
    first = np.array([next(c for c in row if c != 0) for row in v])   # keep the one whose first nonzero comp. > 0
    return v[first > 0]


def ncell_of(natoms):
    n = round((natoms / 4) ** (1 / 3))
    if 4 * n ** 3 != natoms:
        raise ValueError(f"N = {natoms} is not 4 n^3")
    return n


def phi_box(r, L):
    """The Fortran Phi: mean |rho(G)|/N over the 4 box-aligned (111) vectors."""
    n = ncell_of(len(r))
    G = n * np.array([[1, 1, 1], [-1, 1, 1], [1, -1, 1], [1, 1, -1]])
    return np.abs(rho_k(r, L, G)).mean() / len(r)


def phi_max(r, L):
    """max |rho(k)|/N on the |G111| shell, n^2 = 3 ncell^2. Returns (value, n vector)."""
    v = shell_vectors(3 * ncell_of(len(r)) ** 2)
    a = np.abs(rho_k(r, L, v)) / len(r)
    i = int(np.argmax(a))
    return a[i], tuple(int(x) for x in v[i])


def q6_bonds(bonds):
    """Global Q6 from a list of bond vectors (each bond may appear in both directions)."""
    if len(bonds) == 0:
        raise ValueError("no bonds")
    d = np.linalg.norm(bonds, axis=1)
    theta = np.arccos(np.clip(bonds[:, 2] / d, -1, 1))
    phi = np.arctan2(bonds[:, 1], bonds[:, 0])
    qm = np.array([sph_harm_y(6, m, theta, phi).mean() for m in range(-6, 7)])
    return float(np.sqrt(4 * np.pi / 13 * np.sum(np.abs(qm) ** 2)))


def q6(r, L, rc=RC_Q6):
    """Global Q6 with minimum-image neighbours r < rc. Returns (Q6, mean number of neighbours)."""
    d = r[:, None, :] - r[None, :, :]
    d -= L * np.round(d / L)
    dist = np.linalg.norm(d, axis=2)
    i, j = np.nonzero((dist > 0) & (dist < rc))
    return q6_bonds(d[i, j]), len(i) / len(r)


def analyse(rundir, natoms, sigma):
    r, L = read_newconf(Path(rundir) / 'newconf.data', natoms, sigma)
    pm, nv = phi_max(r, L)
    q, z = q6(r, L)
    return dict(phi_box=phi_box(r, L), phi_max=pm, n_max=nv, Q6=q, z=z)


if __name__ == '__main__':
    # Table for all overnight runs -> analysis/order_final.csv  (run from PROJECT/simulation)
    import csv
    import json
    here = Path(__file__).resolve().parent.parent
    cfg = json.loads((here / 'runs' / 'run_config.json').read_text())
    natoms, sigma = cfg['common']['natoms'], cfg['common']['sigma']
    rows = []
    for branch in ['heat', 'melt', 'quench', 'chain']:
        for d in sorted((here / 'runs' / branch).iterdir()):
            summ = (d / 'mc-summary.dat').read_text().splitlines()
            head, vals = summ[0].lstrip('#').split(), summ[-1].split()
            T = float(vals[head.index('T*')])
            res = analyse(d, natoms, sigma)
            rows.append(dict(branch=branch, run=d.name, T=T, U=float(vals[head.index('U*/N')]),
                             Phi=float(vals[head.index('Phi')]), phi_box_final=round(res['phi_box'], 5),
                             phi_max_final=round(res['phi_max'], 5), n_max=' '.join(map(str, res['n_max'])),
                             Q6_final=round(res['Q6'], 5), z_final=round(res['z'], 3)))
            print(f"{branch:7s}{d.name:10s} T={T:5.2f} U={rows[-1]['U']:8.3f} Phi={rows[-1]['Phi']:.3f} "
                  f"phi_max={res['phi_max']:.3f} at {res['n_max']}  Q6={res['Q6']:.3f}")
    out = here / 'analysis' / 'order_final.csv'
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} runs)")
