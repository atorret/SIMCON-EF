"""
Checks of analysis/order.py (run from PROJECT/simulation:  python checks/check_order.py).

1. Perfect fcc (built here, independent of the Fortran code): phi_box = phi_max = 1, Q6 = 0.57452 (literature).
2. Q6 is rotation invariant: 12 fcc bond vectors, random rotations.
3. A crystal rotated in the box: phi_box ~ 0 but phi_max ~ 1 (the reason phi_max exists).
4. Random positions: phi_max and Q6 at the expected noise level.
5. Reader + conventions vs Fortran: phi_box(newconf.data) == last Phi in order-mc_*.dat
   (the last sample is taken after the last move, i.e. on newconf.data).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / 'analysis'))
import order  # noqa: E402

rng = np.random.default_rng(12345)
N, SIGMA, RHO = 500, 3.405, 1.1
ok = True


def check(name, value, target, tol):
    global ok
    good = abs(value - target) <= tol
    ok &= good
    print(f"{'OK ' if good else 'BAD'} {name:45s} {value:.6f}  (target {target} +- {tol})")


def fcc(n, a):
    base = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    cells = np.array([[i, j, k] for i in range(n) for j in range(n) for k in range(n)])
    return ((cells[:, None, :] + base[None]).reshape(-1, 3)) * a


def random_rotation():
    q, rr = np.linalg.qr(rng.normal(size=(3, 3)))
    return q * np.sign(np.diag(rr))


n = 5
a = (4 / RHO) ** (1 / 3)
L = n * a
r = fcc(n, a)

# 1. perfect fcc
check('fcc phi_box', order.phi_box(r, L), 1.0, 1e-12)
pm, nv = order.phi_max(r, L)
check('fcc phi_max', pm, 1.0, 1e-12)
q, z = order.q6(r, L)
check('fcc Q6 (literature 0.57452)', q, 0.57452, 5e-5)
check('fcc neighbours within RC_Q6', z, 12, 0)
check('shell n^2=75 size (4 of (5,5,5) + 24 of (1,5,7))', len(order.shell_vectors(75)), 28, 0)

# 2. rotation invariance of Q6 on the 12 nearest-neighbour bonds
b = np.array([v for v in fcc(3, 1.0) - [1, 1, 1] if 0 < np.linalg.norm(v) < 0.75])
assert len(b) == 12
for _ in range(3):
    check('Q6 of rotated fcc bonds', order.q6_bonds(b @ random_rotation().T), 0.57452, 5e-5)

# 3. perfect fcc ROTATED in the box, as found in chain T*=0.5: (111) along n = (1, 5, 7).
#    B rows = three (111)-type reciprocal vectors (box units): all |n|^2 = 75, pairwise dot +-25 (cos = 1/3),
#    |det B| = 500. They generate the bcc reciprocal lattice of an fcc crystal with exactly 500 sites in the box;
#    real-space sites x satisfy B x / L = integer, i.e. x = L inv(B) m.
B = np.array([[1, 5, 7], [1, -5, 7], [7, -5, -1]])
assert round(abs(np.linalg.det(B))) == 500 and set(np.abs(B @ B.T).ravel()) == {75, 25}
m = np.array(np.meshgrid(*[np.arange(-20, 21)] * 3, indexing='ij')).reshape(3, -1).T
x = (m @ np.linalg.inv(B).T * L) % L
r_rot = np.unique(np.round(x / L, 9) % 1.0, axis=0) * L
check('rotated fcc: number of sites', len(r_rot), 500, 0)
check('rotated fcc: nearest neighbours (12 at r_nn)', order.q6(r_rot, L)[1], 12, 0)
check('rotated fcc phi_box (blind to it)', order.phi_box(r_rot, L), 0.0, 0.05)
pm_rot, nv_rot = order.phi_max(r_rot, L)
check('rotated fcc phi_max (sees it)', pm_rot, 1.0, 1e-9)
check('rotated fcc Q6', order.q6(r_rot, L)[0], 0.57452, 5e-5)
print(f"    peak of the rotated crystal at n = {nv_rot}")

# 4. random positions (ideal gas): noise level of phi_max (max of 28 Rayleigh, sigma = 1/sqrt(2N))
pms = [order.phi_max(rng.uniform(0, L, (N, 3)), L)[0] for _ in range(20)]
check('random phi_max mean (theory ~0.08)', np.mean(pms), 0.08, 0.015)
qs = [order.q6(rng.uniform(0, L, (N, 3)), L)[0] for _ in range(5)]
check('random Q6 mean (noise ~ 1/sqrt(bonds))', np.mean(qs), 0.03, 0.02)

# 5. against the Fortran Phi of the overnight runs
for run in ['heat/T1.00', 'heat/T2.70', 'heat/T3.00', 'chain/14_T0.50']:
    d = HERE / 'runs' / run
    T = run.split('T')[-1]
    last = np.loadtxt(next(d.glob('order-mc_*.dat')))[-1, 1]
    rr, LL = order.read_newconf(d / 'newconf.data', N, SIGMA)
    check(f'{run}: L read', LL, L, 1e-6)
    check(f'{run}: phi_box vs Fortran last Phi', order.phi_box(rr, LL), last, 1e-6)

print('\nALL CHECKS PASSED' if ok else '\nSOME CHECKS FAILED')
sys.exit(0 if ok else 1)
