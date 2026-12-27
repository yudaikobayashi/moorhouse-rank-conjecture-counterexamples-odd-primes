# Difference matrices over the Frobenius group Z_p x| Z_d (order pd, d | p - 1) by SAT:
# rows u_1 = 1, u_2 = id, u_3, ..., u_r with u_k(1) = 1 (pairwise orthogonal orthomorphisms).
# A solution is saved, rebuilt as a net, and the q-ranks of all sets of classes are computed
# from the incidence matrix for every prime q || pd; all stages are tested.
# Usage: python frob_dm.py p d r [seed] [s t]
# With s, t: only matrices invariant under the automorphism h -> h tau^t, tau -> tau^s are sought
# (u_k(phi(x)) = phi(u_k(x)) for all rows); 'NONE' then refers to invariant matrices only.
import itertools, json, sys, time
import numpy as np
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from fam import left_nullspace, subset_dims, element_of_order

p, d, r = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
th = element_of_order(d, p)
G = [(a, z) for a in range(d) for z in range(p)]          # h^a tau^z, h^{-1} tau h = tau^th
n = len(G)
gi = {g: t for t, g in enumerate(G)}
mul = lambda g, h: ((g[0] + h[0]) % d, (pow(th, h[0], p) * g[1] + h[1]) % p)
ONE = (0, 0)
inv = {g: next(h for h in G if mul(g, h) == ONE) for g in G}
for g in G[:6]:
    for h in G:
        for k in G[:6]:
            assert mul(mul(g, h), k) == mul(g, mul(h, k))
M = [[gi[mul(a, b)] for b in G] for a in G]
INV = [gi[inv[g]] for g in G]
m = r - 2                                                 # number of orthomorphisms
top = [0]


def new():
    top[0] += 1
    return top[0]


y = [[[new() for g in range(n)] for x in range(n)] for k in range(m)]
clauses = []


def exactly_one(lits):
    cnf = CardEnc.equals(lits=lits, bound=1, top_id=top[0], encoding=EncType.seqcounter)
    top[0] = max(top[0], cnf.nv)
    clauses.extend(cnf.clauses)


import random
rng = random.Random(seed)
for k in range(m):
    clauses.append([y[k][0][0]])                          # u_k(1) = 1
    for x in range(n):
        exactly_one([y[k][x][g] for g in range(n)])
    for g in range(n):
        exactly_one([y[k][x][g] for x in range(n)])
    for dd in range(n):                                   # x^{-1} u_k(x) = dd  <=>  u_k(x) = x dd
        exactly_one([y[k][x][M[x][dd]] for x in range(n)])
for k, l in itertools.combinations(range(m), 2):
    z = [[new() for dd in range(n)] for x in range(n)]
    for x in range(n):
        for a in range(n):
            for b in range(n):
                clauses.append([-y[k][x][a], -y[l][x][b], z[x][M[INV[a]][b]]])
    for dd in range(n):
        exactly_one([z[x][dd] for x in range(n)])
if len(sys.argv) > 6:
    sa, ta = int(sys.argv[5]), int(sys.argv[6])
    def phi(g):
        out = ONE
        for _ in range(g[0]):
            out = mul(out, (1, ta))
        return mul(out, (0, sa * g[1] % p))
    P = [gi[phi(g)] for g in G]
    assert sorted(P) == list(range(n)) and all(P[M[a][b]] == M[P[a]][P[b]] for a in range(n) for b in range(n))
    print('automorphism s=%d t=%d of order' % (sa, ta), next(e for e in range(1, 99) if all(
        __import__('functools').reduce(lambda v, _: P[v], range(e), x) == x for x in range(n))), flush=True)
    for k in range(m):
        for x in range(n):
            for g in range(n):
                clauses.append([-y[k][x][g], y[k][P[x]][P[g]]])
if seed:                                                  # random phase through random unit assumptions is avoided; shuffle clauses
    rng.shuffle(clauses)
t0 = time.time()
s = Cadical153(bootstrap_with=clauses)
ok = s.solve()
print('group Z_%d x| Z_%d (order %d), %d rows: %s (%.0fs, %d variables, %d clauses)'
      % (p, d, n, r, 'difference matrix FOUND' if ok else 'NONE EXISTS', time.time() - t0, top[0], len(clauses)), flush=True)
if not ok:
    sys.exit()
model = set(v for v in s.get_model() if v > 0)
rows = [[0] * n, list(range(n))] + [[next(g for g in range(n) if y[k][x][g] in model) for x in range(n)] for k in range(m)]
for i, l in itertools.combinations(range(r), 2):
    assert len({M[INV[rows[l][x]]][rows[i][x]] for x in range(n)}) == n
json.dump({'p': p, 'd': d, 'theta': th, 'elements': G, 'rows': rows}, open('frob_dm_%d_%d_r%d%s.json' % (p, d, r, '_sym' if len(sys.argv) > 6 else ''), 'w'))
L = np.zeros(((r + 1) * n, n * n), dtype=np.int64)
for x in range(n):
    for yy in range(n):
        pt = x * n + yy
        for i in range(r):
            L[i * n + M[yy][rows[i][x]], pt] = 1
        L[r * n + x, pt] = 1
for i in range(r + 1):
    for l in range(i + 1, r + 1):
        assert ((L[i * n:(i + 1) * n] @ L[l * n:(l + 1) * n].T) == 1).all()
for q in sorted({p} | {f for f in range(2, d + 1) if d % f == 0 and all(f % g for g in range(2, f)) and (d // f) % f}):
    dd = subset_dims(left_nullspace(L, q), r + 1, n, q)
    worst, viol = -9, []
    for K in range(1, 1 << (r + 1)):
        cls = [c for c in range(r + 1) if (K >> c) & 1]
        for c in cls:
            e = dd[K] - dd[K & ~(1 << c)] - (len(cls) - 1)
            worst = max(worst, e)
            if e > 0:
                viol.append((cls, c, e))
    print('   prime %d: d(all %d classes) = %d, d(rows only) = %d, largest excess over all pairs %d, violating pairs %d %s'
          % (q, r + 1, dd[(1 << (r + 1)) - 1], dd[(1 << r) - 1], worst, len(viol), viol[:3]), flush=True)
