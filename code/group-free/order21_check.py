"""The four rows over the non-abelian group of order 21 stored in order21_four_rows.txt.

Checks (nothing is imported from the program that found the rows):
 - the group axioms for G = Z_7 x| Z_3;
 - the difference-matrix property, and that rows 3, 4 are two orthogonal orthomorphisms of G;
 - the net axioms of the 5-net (four rows and the centre class);
 - d(S) for all 32 sets of classes, for p = 7 and p = 3 (both divide 21 exactly once), and every stage;
 - Theorem 9: dim(C_i meet C_T) and n - dim sigma_i(C_T^perp) computed from their definitions.
"""
from itertools import combinations
import numpy as np
import ff
import nets

P, D, TH = 7, 3, 2          # theta(h) = 2^h, of order 3 in F_7^*
G = [(h, z) for h in range(D) for z in range(P)]


def mul(a, b):              # (h tau^z)(h' tau^z') = h h' tau^(theta(h') z + z')
    return ((a[0] + b[0]) % D, (pow(TH, b[0], P) * a[1] + b[1]) % P)


def inv(a):
    for b in G:
        if mul(a, b) == (0, 0):
            return b


assert all(mul(mul(a, b), c) == mul(a, mul(b, c)) for a in G for b in G for c in G)
assert all(mul(a, (0, 0)) == a == mul((0, 0), a) for a in G)
assert all(mul(inv(a), a) == (0, 0) for a in G)
assert any(mul(a, b) != mul(b, a) for a in G for b in G)
print("group of order 21: associative, identity, inverses, non-abelian: True")

rows = []
for line in open("order21_four_rows.txt"):
    if line.startswith("#") or not line.strip():
        continue
    rows.append([tuple(int(t) for t in e.split(":")) for e in line.split()])
assert len(rows) == 4 and all(len(r) == 21 for r in rows)
print("difference matrix (x -> u_l(x)^-1 u_i(x) bijective for all 12 ordered pairs):",
      nets.is_difference_matrix(rows, mul, inv, G))
assert nets.is_difference_matrix(rows, mul, inv, G)
assert rows[0] == [(0, 0)] * 21 and rows[1] == G
u3 = dict(zip(G, rows[2])); u4 = dict(zip(G, rows[3]))
for u in (u3, u4):
    assert len(set(u.values())) == 21 and len({mul(inv(x), u[x]) for x in G}) == 21
assert len({mul(inv(u3[x]), u4[x]) for x in G}) == 21
print("rows 3 and 4 are orthomorphisms of G, orthogonal to each other: True")

n = 21
classes = nets.dm_net(rows, mul, G)
print("net axioms for the 5-net (10 pairs of classes):", nets.check_net(classes, n))
labels = ["row1", "row2", "row3", "row4", "centre"]
for p in (7, 3):
    full = tuple(range(5))
    d = nets.report("5-net of order 21", classes, n, p, labels,
                    direct=[full, (0, 1, 2, 3), (0, 1, 2), (1, 2, 3, 4), (0, 4)])
    print("    d(four rows) = %d, d(four rows and centre) = %d; d by number of classes:" % (d[(0, 1, 2, 3)], d[full]),
          {s: sorted({d[S] for S in d if len(S) == s}) for s in range(1, 6)})
    # Theorem 9 (a) from the definitions, for every class i and T = the other four classes
    for i in range(5):
        T = [c for c in range(5) if c != i]
        Ci = nets.incidence(classes, n, [i]).T
        CT = nets.incidence(classes, n, T).T
        rT = ff.rank(CT, p)
        inter = n + rT - ff.rank(np.vstack([Ci, CT]), p)          # dim(C_i meet C_T)
        perp = ff.nullspace(CT, p)                                  # C_T^perp
        prof = (perp @ Ci.T) % p                                    # sigma_i of its elements
        second = n - ff.rank(prof, p)
        inc = d[full] - d[tuple(T)]
        assert inter == second == inc, (i, inter, second, inc)
        print("    class %-6s: inc = %d = dim(C_i meet C_T) = n - dim sigma_i(C_T^perp)" % (labels[i], inc))
