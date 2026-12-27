"""The Howard-Myrvold 4-net of order 10 (squares as printed on Moorhouse's page, file howard_myrvold_squares.txt).

 - Latin, orthogonal, net axioms; 2-ranks of the 4-net and of its 3-subnets; all stages for p = 2 and p = 5.
 - Theorem 9(a) for p = 2 from the definitions: dim(C_i meet C_T) and n - dim sigma_i(C_T^perp).
 - Transversals of each 3-subnet T (sets of 10 points meeting every line of T once), and the dimension of the
   span of the differences of their i-profiles over F_2 ([N1], Proposition B(2)).
 - Proposition 10: for each class i, all collineations that fix every line of class i,
     (A) fixing each of the other three classes, (B) permuting the other three classes in any way.
   The enumeration is complete: such a collineation is determined by the image of one line of a second class
   (10 candidates in case (A), 60 in case (B)), and every candidate is extended and tested on all points.
"""
from itertools import permutations
import numpy as np
import ff
import nets

n = 10
txt = [l.strip() for l in open("howard_myrvold_squares.txt") if l.strip() and not l.startswith("#")]
A = [[int(c) for c in l] for l in txt[:10]]
B = [[int(c) for c in l] for l in txt[10:20]]
for M in (A, B):
    assert all(sorted(r) == list(range(n)) for r in M) and all(sorted(c) == list(range(n)) for c in zip(*M))
assert len({(A[r][c], B[r][c]) for r in range(n) for c in range(n)}) == n * n
print("two Latin squares of order 10, orthogonal: True")

# point (r, c) = r*n + c; line label of a point in each class
lab = [lambda r, c: r, lambda r, c: c, lambda r, c: A[r][c], lambda r, c: B[r][c]]
names = ["rows", "columns", "symbols of square 1", "symbols of square 2"]
L = [[lab[k](r, c) for r in range(n) for c in range(n)] for k in range(4)]     # L[k][point]
classes = [[[q for q in range(n * n) if L[k][q] == s] for s in range(n)] for k in range(4)]
print("net axioms (6 pairs of classes):", nets.check_net(classes, n))

for p in (2, 5):
    d = nets.report("Howard-Myrvold 4-net", classes, n, p, names,
                    direct=[(0, 1, 2, 3), (0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)])
    print("    rank_p of the 4-net: %d; of the 3-subnets: %s" %
          (4 * n - d[(0, 1, 2, 3)], [3 * n - d[S] for S in d if len(S) == 3]))
    if p == 2:
        for i in range(4):
            T = [c for c in range(4) if c != i]
            Ci = nets.incidence(classes, n, [i]).T
            CT = nets.incidence(classes, n, T).T
            inter = n + ff.rank(CT, p) - ff.rank(np.vstack([Ci, CT]), p)
            perp = ff.nullspace(CT, p)
            sig = ff.rank((perp @ Ci.T) % p, p)
            assert inter == n - sig == d[(0, 1, 2, 3)] - d[tuple(T)]
            print("    class %-20s: dim(C_i meet C_T) = %d, dim sigma_i(C_T^perp) = %d  (stage needs <= 3)" % (names[i], inter, sig))

# point with given labels in two classes
pt = {}
for q in range(n * n):
    for a in range(4):
        for b in range(4):
            if a != b:
                pt[(a, L[a][q], b, L[b][q])] = q


def collineations_fixing_lines_of(i, target):
    """All bijections g of the points with: every line of class i fixed, and class c mapped to class target[c]
    (target is a dict on the three other classes, a permutation of them)."""
    others = [c for c in range(4) if c != i]
    a, b = others[0], others[1]
    found = []
    for t1 in range(n):                       # image of the line 0 of class a: line t1 of class target[a]
        # points (s, a-line 0) -> (s, target[a]-line t1); this fixes the map beta on the lines of class b
        beta = {}
        ok = True
        for s in range(n):
            q = pt[(i, s, a, 0)]
            q2 = pt[(i, s, target[a], t1)]
            beta[L[b][q]] = L[target[b]][q2]
        if len(set(beta.values())) != n:
            continue
        # every point is (s, b-line); its image is (s, target[b]-line beta)
        g = [pt[(i, L[i][q], target[b], beta[L[b][q]])] for q in range(n * n)]
        if len(set(g)) != n * n:
            continue
        for c in others:                      # lines of class c go to lines of class target[c]
            img = {}
            for q in range(n * n):
                if img.setdefault(L[c][q], L[target[c]][g[q]]) != L[target[c]][g[q]]:
                    ok = False
                    break
            if not ok or len(set(img.values())) != n:
                ok = False
                break
        if ok:
            found.append(g)
    return found


ident = list(range(n * n))
for i in range(4):
    others = [c for c in range(4) if c != i]
    A_ = collineations_fixing_lines_of(i, {c: c for c in others})
    B_ = []
    for perm in permutations(others):
        B_ += collineations_fixing_lines_of(i, dict(zip(others, perm)))
    assert ident in A_
    print("direction %-20s: collineations fixing every line of this class: %d fixing each other class, %d in all; non-identity: %d"
          % (names[i], len(A_), len(B_), sum(g != ident for g in B_)))


def transversals(T):
    a, b, c = T
    res = []
    pts_on = [[q for q in range(n * n) if L[a][q] == s] for s in range(n)]

    def rec(s, ub, uc, cur):
        if s == n:
            res.append(tuple(cur))
            return
        for q in pts_on[s]:
            mb, mc = 1 << L[b][q], 1 << L[c][q]
            if not (ub & mb) and not (uc & mc):
                cur.append(q)
                rec(s + 1, ub | mb, uc | mc, cur)
                cur.pop()

    rec(0, 0, 0, [])
    return res


for i in range(4):
    T = [c for c in range(4) if c != i]
    tr = transversals(T)
    prof = np.zeros((len(tr), n), dtype=np.int64)
    for k, t in enumerate(tr):
        for q in t:
            prof[k, L[i][q]] += 1
    diff = (prof[1:] - prof[0]) % 2
    print("class %-20s: transversals of the other three classes: %d; differences of their profiles span dimension %d over F_2 (n - 4 = 6)"
          % (names[i], len(tr), ff.rank(diff, 2)))
