"""Independent reconstruction of the 8-net of order 63 = 9*7 over G = Z_7 x| F_9 (d = 3), p = 7.
Builds the group and the difference matrix from the definitions, checks the net axioms directly,
writes the explicit tables, and computes the 7-rank of every one of the 255 sets of classes."""
import itertools, sys, time
import numpy as np
from gf import rref, rank
from netlib import SemiDirect, Net, check_difference_matrix

t0 = time.time()
p = 7
out = open(sys.argv[1] if len(sys.argv) > 1 else "order63.out", "w", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); out.write(s + "\n"); out.flush()

# F_9 = F_3[i]/(i^2+1); element a + b i <-> (a, b)
def f9mul(x, y):
    a, b = x; c, d = y
    return ((a * c - b * d) % 3, (a * d + b * c) % 3)
theta = lambda h: pow(2, h[0], 7)          # theta(a + b i) = 2^a, order 3 in F_7^*
G = SemiDirect(p, [3, 3], theta)
n = G.n
assert n == 63
assert n % p == 0 and n % (p * p) != 0, "p must divide n exactly once"

mu  = [(1, 0), (0, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2)]   # 1, 0, i, 1+i, 2+i, 2i, 1+2i
lam = [0, 1, 2, 3, 4, 5, 6]
t   = [0, 0, 0, 0, 1, 1, 2]
r = len(mu)
F9 = G.H
inv7 = lambda a: pow(a, p - 2, p)
# X = F_9 x F_7, x = (j, w) <-> index hidx(j)*7 + w (same encoding as G as a set)
rows = []
for i in range(r):
    u = np.zeros(n, dtype=np.int64)
    for j in F9:
        e = f9mul(mu[i], j)
        th_i = theta(e)
        k_i = (t[i] * inv7(theta(f9mul(mu[0], j)))) % p     # k_i = t_i theta_0^{-1}
        for w in range(p):
            u[G.hidx[j] * p + w] = G.elem(e, th_i * (lam[i] * w + k_i))
    rows.append(u)

# Theorem 4 hypothesis: the 6x6 matrix (lam_i^b t_i^c), b + c <= 2, i = 1..6, is invertible
mons = [(b, c) for b in range(3) for c in range(3) if b + c <= 2]
Mx = np.array([[pow(lam[i], b, p) * pow(t[i], c, p) % p if (b, c) != (0, 0) else 1 for (b, c) in mons]
               for i in range(1, r)])
say("Theorem 4 hypothesis: rank of (lam_i^b t_i^c)_{b+c<=2} over F_7 =", rank(Mx, p), "(need 6)")

say("difference matrix property:", check_difference_matrix(G, rows))
net = Net(G, rows)
say("net axioms (every two lines of different classes meet in exactly one point, all 28 pairs of classes):", net.check())

# ---- explicit tables
with open("order63_net_tables.txt", "w", encoding="utf-8") as T:
    T.write("# 8-net of order 63 over G = Z_7 x| F_9, p = 7\n")
    T.write("# Group: element index g = 7*h + z <-> h tau^z, with h = a + b i in F_9 = F_3[i]/(i^2+1) encoded h = 3*a + b,\n")
    T.write("#   z in F_7.  Product: (h, z)(h', z') = (h + h', theta(h') z + z'),  theta(a + b i) = 2^a mod 7.\n")
    T.write("#   So h^-1 tau h = tau^theta(h); identity = index 0; tau = index 1.\n")
    T.write("# Columns x = 0..62 <-> (j, w) with j = 3*a + b (j = a + b i in F_9), w in F_7, x = 7*j + w.\n")
    T.write("# Row i is u_i(x) = (mu_i j) tau^{theta(mu_i j)(lam_i w + t_i theta(j)^-1)}.\n")
    T.write("# mu = 1, 0, i, 1+i, 2+i, 2i, 1+2i;  lam = 0..6;  t = 0,0,0,0,1,1,2.\n")
    T.write("# Net: points (x, y), x in 0..62, y in G.  Class i (i = 0..6): the line of (x, y) is y*u_i(x) (group product).\n")
    T.write("#      Class 7 (= infinity, the centre class): the line of (x, y) is x.\n")
    T.write("# Difference matrix (7 rows x 63 columns), entries are group indices:\n")
    for i in range(r):
        T.write("u%d: %s\n" % (i, " ".join(str(int(v)) for v in rows[i])))
    T.write("# Multiplication table of G (63 rows, row g, column g' = index of g*g'):\n")
    for g in range(n):
        T.write(" ".join(str(int(v)) for v in G.mul[g]) + "\n")
say("tables written to order63_net_tables.txt")

# ---- ranks
classes = list(range(r + 1))      # 0..6 rows, 7 = infinity
A = net.incidence(classes)        # 3969 x 504
say("incidence matrix", A.shape)
B, piv = rref(A, p)
say("rank_7 of the 8-net (full elimination on the 3969 x 504 incidence matrix):", len(piv),
    " = 8n -", 8 * n - len(piv), " (%.1fs)" % (time.time() - t0))
# rank of a set S of classes = rank of the columns S of A = rank of the columns S of the row basis B
rk = {}
for k in range(1, r + 2):
    for S in itertools.combinations(classes, k):
        cols = [c * n + s for c in S for s in range(n)]
        rk[S] = rank(B[:, cols], p)
say("ranks of all 255 sets of classes computed (%.1fs)" % (time.time() - t0))
# direct check of the key ranks on their own incidence matrices
full = tuple(classes); no0 = tuple(c for c in classes if c != 0)
for S in [full, no0, tuple(range(r)), tuple(c for c in classes if c not in (0, 1))]:
    d = rank(net.incidence(list(S)), p)
    assert d == rk[S], (S, d, rk[S])
say("direct incidence-matrix ranks agree for", full, no0, tuple(range(r)))

dimN = {S: n * len(S) - rk[S] for S in rk}
dimN[()] = 0
viol = []
npairs = 0
for S in rk:
    if len(S) < 2:
        continue
    for c in S:
        T_ = tuple(x for x in S if x != c)
        inc = dimN[S] - dimN[T_]
        npairs += 1
        excess = inc - (len(S) - 1)
        if excess > 0:
            viol.append((S, c, excess, rk[S], rk[T_]))
say("pairs (set of classes, omitted class) tested:", npairs)
say("violations of Moorhouse's inequality rank(S) - rank(S - c) >= n - |S| + 1:")
for S, c, e, a, b in viol:
    say("  classes %s (7 = infinity), omit %d: ranks %d - %d = %d < %d  (excess %d)"
        % (S, c, a, b, a - b, n - len(S) + 1, e))
say("rank of the 8-net:", rk[full], "; without row 0:", rk[no0], "; difference", rk[full] - rk[no0],
    "; conjectured bound", n - 8 + 1)
say("the eight 7-subnets and their ranks:")
for c in classes:
    S = tuple(x for x in classes if x != c)
    say("  omit class %d: rank %d" % (c, rk[S]))
say("dim N by number of classes:", {k: sorted(set(dimN[S] for S in rk if len(S) == k)) for k in range(1, r + 2)})
say("time %.1fs" % (time.time() - t0))
