# Self-contained check (pure Python integers, no other file needed) of the explicit 5-net of order n = 4p
# that violates Moorhouse's original rank conjecture at stage 5 for the odd prime p >= 5.
#   G = <tau, c, s>: dihedral of order 4p, tau^p = 1, c central involution, s tau s = tau^{-1}.
#   Encoding: g = c^a s^b tau^z  <->  (a, b, z);   tau^z s = s tau^{-z}.
#   Columns x = (j, w), j = (j1, j2) in F_2^2, w in F_p.  Rows i = 1..4:
#       u_i(x) = c^{g_i.j} s^{a_i.j} tau^{eps_i(j) (lam_i w + k_i(j))},  eps_i(j) = (-1)^{a_i.j},
#       a = (00, 10, 01, 11), g = (00, 11, 10, 01), lam = (0, 1, 2, 3), k_2(j) = (-1)^{j1+j2}, k_1 = k_3 = k_4 = 0.
#   Points (x, y), y in G.  Class inf: x.  Class i: the line through (x, y) has label y * u_i(x).
import sys
p = int(sys.argv[1]) if len(sys.argv) > 1 else 5
n = 4 * p
def mul(g, h):   # (a,b,z)(a',b',z') = c^{a+a'} s^b tau^z s^b' tau^z' = c^{a+a'} s^{b+b'} tau^{(-1)^{b'} z + z'}
    return (g[0] ^ h[0], g[1] ^ h[1], ((-g[2] if h[1] else g[2]) + h[2]) % p)
els = [(a, b, z) for a in range(2) for b in range(2) for z in range(p)]
idx = {g: t for t, g in enumerate(els)}
# group axioms (associativity) as a sanity check of the encoding
import itertools, random
random.seed(0)
for _ in range(2000):
    f, g, h = (random.choice(els) for _ in range(3))
    assert mul(mul(f, g), h) == mul(f, mul(g, h))
assert all(mul((0, 1, 0), mul((0, 0, z), (0, 1, 0))) == (0, 0, (-z) % p) for z in range(p))
A = [(0, 0), (1, 0), (0, 1), (1, 1)]; Gv = [(0, 0), (1, 1), (1, 0), (0, 1)]; lam = [0, 1, 2, 3]
def dot(u, v): return (u[0] * v[0] + u[1] * v[1]) % 2
cols = [((j1, j2), w) for j1 in range(2) for j2 in range(2) for w in range(p)]
def u(i, x):
    j, w = x
    eps = -1 if dot(A[i], j) else 1
    k = ((-1) ** (j[0] + j[1])) if i == 1 else 0
    return (dot(Gv[i], j), dot(A[i], j), (eps * (lam[i] * w + k)) % p)
lab = [[[xi for y in els] for xi in range(n)]] + [[[idx[mul(y, u(i, x))] for y in els] for x in cols] for i in range(4)]
for a in range(5):
    for b in range(a):
        assert len(set((lab[a][x][y], lab[b][x][y]) for x in range(n) for y in range(n))) == n * n
print('order', n, ': 5 parallel classes, any two lines of different classes meet in exactly one point: OK')
def rank(cls):
    rows = []
    for q, a in enumerate(cls):
        for L in range(n):
            rows.append([1 if lab[a][x][y] == L else 0 for x in range(n) for y in range(n)])
    rk = 0
    for col in range(n * n):
        pv = next((t for t in range(rk, len(rows)) if rows[t][col]), None)
        if pv is None: continue
        rows[rk], rows[pv] = rows[pv], rows[rk]
        iv = pow(rows[rk][col], p - 2, p); rows[rk] = [(v * iv) % p for v in rows[rk]]
        for t in range(len(rows)):
            if t != rk and rows[t][col]:
                f = rows[t][col]; rows[t] = [(v - f * w) % p for v, w in zip(rows[t], rows[rk])]
        rk += 1
        if rk == len(rows): break
    return rk
r5 = rank([0, 1, 2, 3, 4]); print('rank_p of the 5-net:', r5, '= 5n -', 5 * n - r5)
for om in range(5):
    r4 = rank([a for a in range(5) if a != om])
    print('omit class', 'inf' if om == 0 else om, ': rank_p =', r4, '= 4n -', 4 * n - r4, ' difference', r5 - r4, '(conjecture: >=', n - 4, ')', 'VIOLATED' if r5 - r4 < n - 4 else '')
