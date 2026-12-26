# Second recheck, method A: read order63_net_tables.txt (one level up) and check the net directly.
# Uses only lin2.py (own elimination). Does not import any program of the first recheck.
import os, sys, time, itertools
import numpy as np
from lin2 import rank

p = 7
here = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(here, "..", "order63_net_tables.txt")
rows, mult = [], []
with open(path) as fh:
    for line in fh:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith("u"):
            rows.append([int(t) for t in s.split(":")[1].split()])
        else:
            mult.append([int(t) for t in s.split()])
n = len(mult)
M = np.array(mult)
U = np.array(rows)
print("order", n, "rows", U.shape)
t0 = time.time()
# group axioms
assert M.shape == (n, n)
assert all(sorted(r) == list(range(n)) for r in M) and all(sorted(c) == list(range(n)) for c in M.T)
e = [g for g in range(n) if all(M[g, h] == h for h in range(n))]
assert e == [0]
assoc = all((M[M[a], :] == M[a][M]).all() for a in range(n))  # (a b) c == a (b c) for all b, c
print("Latin square, identity 0, associative:", assoc)
inv = [int(np.flatnonzero(M[g] == 0)[0]) for g in range(n)]
# difference matrix: x -> u_l(x)^{-1} u_i(x) bijective
dm = all(sorted(M[inv[U[l, x]], U[i, x]] for x in range(n)) == list(range(n))
         for i in range(len(U)) for l in range(len(U)) if i != l)
print("difference matrix property:", dm)
# lines: class c in 0..6 (rows), 7 = infinity; point (x, y) -> index x*n + y
K = len(U) + 1
lab = np.zeros((K, n * n), dtype=np.int64)
for x in range(n):
    for y in range(n):
        P = x * n + y
        for c in range(len(U)):
            lab[c, P] = M[y, U[c, x]]
        lab[K - 1, P] = x
# net axioms directly: each class is a partition into n lines of n points; two lines of
# different classes meet in exactly one point
ok = True
for c in range(K):
    ok &= (np.bincount(lab[c], minlength=n) == n).all()
for a, b in itertools.combinations(range(K), 2):
    cnt = np.zeros((n, n), dtype=np.int64)
    np.add.at(cnt, (lab[a], lab[b]), 1)
    ok &= (cnt == 1).all()
print("net axioms (28 pairs of classes, every two lines of different classes meet once):", bool(ok))


def inc(classes):
    A = np.zeros((n * n, n * len(classes)), dtype=np.int64)
    for t, c in enumerate(classes):
        A[np.arange(n * n), t * n + lab[c]] = 1
    return A


res = {}
for name, cl in [("8-net", list(range(8))), ("omit row 0", list(range(1, 8))),
                 ("rows 0-5 + inf", [0, 1, 2, 3, 4, 5, 7]), ("rows 1-5 + inf", [1, 2, 3, 4, 5, 7]),
                 ("rows 0-6 (no inf)", list(range(7)))]:
    t1 = time.time()
    r = rank(inc(cl), p)
    res[name] = r
    print(f"rank_7 {name:20s} = {r}  ({time.time()-t1:.1f}s)")
d1 = res["8-net"] - res["omit row 0"]
print("8-net minus row 0:", d1, " conjectured >=", n - 8 + 1)
d2 = res["rows 0-5 + inf"] - res["rows 1-5 + inf"]
print("7-subnet {0..5,inf} minus row 0:", d2, " conjectured >=", n - 7 + 1)
print("time %.1fs" % (time.time() - t0))
