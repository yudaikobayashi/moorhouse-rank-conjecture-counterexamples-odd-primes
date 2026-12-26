# Second recheck of Theorem 4': g_k from its definition, compared with rho_k - rho_{k-1}, where rho_k is
# the rank of the evaluation matrix of all monomials lam^b t^c (b + c <= k) at the points.
# Also recomputes the bounds of the explicit instances (points copied from thm4_points.out).
import numpy as np
from lin2 import rank, nullspace


def ev(pts, mons, p):
    return np.array([[pow(l, b, p) * pow(t, c, p) % p for (b, c) in mons] for (l, t) in pts], dtype=np.int64)


def gk_def(pts, k, p):
    B = [(b, c) for s in range(k + 1) for b in range(1, s + 1) for c in [s - b]]
    A = [(0, c) for c in range(k + 1)]
    Z = nullspace(ev(pts, B, p).T, p)  # c with sum_i c_i lam_i^b t_i^g = 0 for the monomials of B
    if Z.shape[0] == 0:
        return 0
    return rank(Z @ ev(pts, A, p) % p, p)


def rho(pts, k, p):
    if k < 0:
        return 0
    return rank(ev(pts, [(b, s - b) for s in range(k + 1) for b in range(s + 1)], p), p)


rng = np.random.default_rng(5)
bad = 0
for trial in range(300):
    p = int(rng.choice([7, 11, 13, 31]))
    d = int(rng.integers(2, 6))
    m = int(rng.integers(1, 17))
    pts = [(int(rng.integers(1, p)), int(rng.integers(0, p))) for _ in range(m)]
    for k in range(1, d):
        if gk_def(pts, k, p) != rho(pts, k, p) - rho(pts, k - 1, p):
            bad += 1
print("random point sets: g_k = rho_k - rho_{k-1} failures:", bad)

inst = [
    ("order 63", 3, 7, [1, 2, 3, 4, 5, 6], [0, 0, 0, 1, 1, 2]),
    ("order 3328, r=11", 4, 13, [6, 3, 7, 1, 2, 10, 5, 9, 11, 4], [0, 8, 3, 0, 1, 6, 6, 1, 3, 1]),
    ("order 3328, r=9", 4, 13, [10, 5, 9, 2, 4, 12, 6, 1], [2, 9, 0, 1, 1, 12, 9, 5]),
    ("order 775, r=16", 5, 31, [16, 19, 10, 11, 13, 29, 18, 6, 27, 1, 22, 7, 15, 4, 28],
     [14, 20, 11, 18, 24, 30, 30, 21, 22, 11, 15, 30, 29, 20, 6]),
    ("order 117, r=7", 3, 13, [4, 1, 7, 6, 5, 12], [11, 8, 2, 8, 5, 6]),
]
for name, d, p, lam, t in inst:
    pts = list(zip(lam, t))
    r = len(pts) + 1
    assert len(set(lam)) == len(lam) and 0 not in lam and r <= p and (p - 1) % d == 0
    g = [gk_def(pts, k, p) for k in range(1, d)]
    bound = 1 + sum(g) + g[-1]
    print(f"{name}: d={d} p={p} rows r={r} g_k={g} bound={bound} = 2 rho_(d-1) - rho_(d-2) = "
          f"{2 * rho(pts, d - 1, p) - rho(pts, d - 2, p)}; allowed {r}; excess >= {bound - r}")
