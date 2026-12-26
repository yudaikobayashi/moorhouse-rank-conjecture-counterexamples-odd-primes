# Second recheck, method B: build the order-63 net from its definition (section 5 of the note),
# compare with order63_net_tables.txt, compute the relation dimensions of all 255 sets of classes,
# list all violations, the quantities of Theorem 4', and check Theorems 1-3 on all sets of rows.
import os, time, itertools
import numpy as np
from lin2 import rank, nullspace
from mynet import Group, Net, is_dm, family_rows, all_dims, theorem_checks

t0 = time.time()
p = 7
F9 = [(a, b) for a in range(3) for b in range(3)]  # index 3a + b <-> a + b i, i^2 = -1
idx = {v: k for k, v in enumerate(F9)}
add = [[idx[((a + c) % 3, (b + d) % 3)] for (c, d) in F9] for (a, b) in F9]
mul = [[idx[((a * c - b * d) % 3, (a * d + b * c) % 3)] for (c, d) in F9] for (a, b) in F9]
theta = [pow(2, a, p) for (a, b) in F9]
G = Group(p, add, theta)
print("G = Z_7 x| F_9: order", G.n, "order of theta", G.d, "|C|", len(G.C), "generators", G.gens)
mus = [idx[v] for v in [(1, 0), (0, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2)]]
lams = list(range(7))
ts = [0, 0, 0, 0, 1, 1, 2]
th0inv = [pow(theta[mul[mus[0]][j]], p - 2, p) for j in range(9)]
ks = [[t * th0inv[j] % p for j in range(9)] for t in ts]
U = family_rows(G, add, mul, mus, lams, ks)
print("difference matrix:", is_dm(G, U))

# compare with the tables
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "order63_net_tables.txt")
trows, tmult = [], []
for line in open(path):
    s = line.strip()
    if not s or s.startswith("#"):
        continue
    (trows if s.startswith("u") else tmult).append([int(t) for t in (s.split(":")[1] if s.startswith("u") else s).split()])
print("tables equal to the construction: rows", np.array_equal(np.array(trows), np.array(U)),
      " multiplication", np.array_equal(np.array(tmult), G.mult))

net = Net(G, U)
print("net axioms:", net.axioms())
info, D = all_dims(net, direct=False)
print("dim N of the 8-net:", D, " rank", 8 * 63 - D)
# direct incidence ranks for some sets, compared with the restriction method
for S in [list(range(8)), list(range(1, 8)), [0, 1, 2, 3, 4, 5, 7], [1, 2, 3, 4, 5, 7], [0, 2, 3, 6, 7], [0, 1, 2, 3, 4, 5, 6]]:
    rd = rank(net.incidence(S), p)
    print("  classes", S, "rank direct", rd, " restriction", 63 * len(S) - info[frozenset(S)])
    assert rd == 63 * len(S) - info[frozenset(S)]
viol = []
npairs = 0
for s in range(2, 9):
    for S in itertools.combinations(range(8), s):
        for c in S:
            npairs += 1
            T = [x for x in S if x != c]
            rk_S = 63 * s - info[frozenset(S)]
            rk_T = 63 * (s - 1) - info[frozenset(T)]
            if rk_S - rk_T < 63 - s + 1:
                viol.append((S, c, rk_S, rk_T, (63 - s + 1) - (rk_S - rk_T)))
print("pairs tested", npairs, " violations", len(viol))
for v in viol:
    print("  classes", v[0], "(7 = inf) omit", v[1], ": ranks", v[2], "-", v[3], "=", v[2] - v[3], "excess", v[4])
bynum = {}
for S in itertools.combinations(range(8), 0):
    pass
for s in range(1, 9):
    bynum[s] = sorted(set(info[frozenset(S)] for S in itertools.combinations(range(8), s)))
print("dim N by number of classes:", bynum)

# Theorem 4' for these points
pts = [(lams[i], ts[i]) for i in range(1, 7)]
mons = [(b, g) for s in range(3) for b in range(s + 1) for g in [s - b]]
Mm = np.array([[pow(l, b, p) * pow(t, g, p) % p for (b, g) in mons] for (l, t) in pts])
print("monomials", mons, " rank of the 6x6 matrix:", rank(Mm, p))
gk = []
for k in (1, 2):
    B = [(b, g) for (b, g) in mons if b >= 1 and b + g <= k]
    A = [(0, g) for g in range(k + 1)]
    MB = np.array([[pow(l, b, p) * pow(t, g, p) % p for (l, t) in pts] for (b, g) in B])
    Z = nullspace(MB, p)
    MA = np.array([[pow(l, b, p) * pow(t, g, p) % p for (l, t) in pts] for (b, g) in A])
    gk.append(rank(MA @ Z.T % p, p))
print("g_k =", gk, " bound 1 + sum g_k + g_{d-1} =", 1 + sum(gk) + gk[-1], " allowed", 7)

# Theorems 1-3 on all sets of rows
log = print
theorem_checks(G, U, info, log, "order 63 net, all sets of >= 2 rows")
print("time %.1fs" % (time.time() - t0))
