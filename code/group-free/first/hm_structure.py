# The Howard-Myrvold 4-net of order 10 (squares as printed on Moorhouse's page), p = 2:
# for every class i, the space W_i = pi_i(N_K) of i-components of relations, its weights,
# and the test of Proposition B (profiles of transversals of the 3-subnet T = K \ i).
import itertools
import numpy as np
from fam import nullspace, rank

G = """00 67 58 49 83 72 91 16 25 34
76 11 84 57 29 93 08 35 60 42
85 48 22 96 71 09 37 63 14 50
94 75 69 33 07 18 82 40 51 26
38 92 17 70 44 86 59 21 03 65
27 39 90 81 68 55 74 02 46 13
19 80 73 28 95 47 66 54 32 01
61 53 36 04 12 20 45 77 88 99
43 24 05 62 56 31 10 89 97 78
52 06 41 15 30 64 23 98 79 87"""
n, p = 10, 2
rows = [r.split() for r in G.split('\n')]
A = [[int(x[0]) for x in r] for r in rows]
B = [[int(x[1]) for x in r] for r in rows]
cls = [lambda i, j: i, lambda i, j: j, lambda i, j: A[i][j], lambda i, j: B[i][j]]
names = ['rows', 'columns', 'square A', 'square B']
pts = [(i, j) for i in range(n) for j in range(n)]
coord = [[cls[c](i, j) for c in range(4)] for (i, j) in pts]     # point -> its 4 lines
M = np.zeros((100, 40), dtype=np.int64)                          # points x lines
for t, co in enumerate(coord):
    for c in range(4):
        M[t, c * n + co[c]] = 1
N = nullspace(M, p)
print('dim N_K =', N.shape[0], ' rank =', 40 - N.shape[0])


def transversals(T):
    """All transversals of the 3-net T (list of 3 classes): n points, one on each line of each class."""
    c0, c1, c2 = T
    by0 = [[t for t in range(100) if coord[t][c0] == v] for v in range(n)]
    out = []
    used1, used2, cur = [False] * n, [False] * n, []

    def rec(v):
        if v == n:
            out.append(cur[:])
            return
        for t in by0[v]:
            a, b = coord[t][c1], coord[t][c2]
            if not used1[a] and not used2[b]:
                used1[a] = used2[b] = True
                cur.append(t)
                rec(v + 1)
                cur.pop()
                used1[a] = used2[b] = False
    rec(0)
    return out


for i in range(4):
    T = [c for c in range(4) if c != i]
    own = [i * n + t for t in range(n)]
    dT = N.shape[0] - rank(N[:, own], p)            # relations with zero i-component = N_T
    W = N[:, i * n:(i + 1) * n]
    dimW = rank(W, p)
    R, _ = __import__('fam').rref(W, p)
    wts = {}
    for coef in itertools.product(range(2), repeat=R.shape[0]):
        v = (np.array(coef) @ R) % 2
        wts[int(v.sum())] = wts.get(int(v.sum()), 0) + 1
    tr = transversals(T)
    prof = np.zeros((len(tr), n), dtype=np.int64)
    for a, t in enumerate(tr):
        for pt in t:
            prof[a, coord[pt][i]] += 1
    diffs = (prof[1:] - prof[0]) % p if len(tr) > 1 else np.zeros((0, n), dtype=np.int64)
    rk = rank(np.unique(diffs, axis=0), p) if len(tr) > 1 else 0
    # every w in W must be orthogonal to every profile difference
    orth = bool(((diffs @ R.T) % p == 0).all()) if len(tr) > 1 else True
    print('omit %-9s: dim N_T = %d, inc = dim W = %d (allowed 3), weights of W %s; '
          'transversals of T: %d, their profile differences span dim %d (so inc <= %d), W orthogonal to them: %s'
          % (names[i], dT, dimW, sorted(wts.items()), len(tr), rk, n - rk, orth))
