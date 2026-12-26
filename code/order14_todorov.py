"""Four MOLS of order 14 from the permutation array of Janiszczak and Staszewski (arXiv:1812.06886),
which they identify with Todorov's difference matrix.  Ranks, and comparison with the squares in SageMath."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import Counter
from itertools import permutations
import check_known_nets as C

n = 14
def perm(s, m):
    f = list(range(m))
    for c in s.strip("()").split(")("):
        c = [int(x) - 1 for x in c.split(",")]
        for a, b in zip(c, c[1:] + c[:1]): f[a] = b
    return tuple(f)
U = [perm("(2,3,5)(4,7,6)(9,10,12)(11,14,13)(16,17,19)(18,21,20)(23,24,26)(25,28,27)", 28),
     perm("(1,2,3,4,5,6,7)(8,9,10,11,12,13,14)(15,16,17,18,19,20,21)(22,23,24,25,26,27,28)", 28)]
R = [perm(s, 14) for s in ("(1,2,4,3,12)(5,10,14,8,7)(6,9)(11,13)", "(1,10,8)(2,9,6,14)(4,5)(7,12,11)",
     "(1,6,14,8,3,2,13,10,4,7,9,11)(5,12)", "(1,2,8,14,5,7,12,10,6,3,13,9)")]
S, sizes = set(), []
for r in R:
    orb, todo = {r}, [r]
    while todo:
        f = todo.pop()
        for u in U:                               # graph {(i, f(i))} moved by u on 14 + 14 points
            g = [0] * n
            for i in range(n): g[u[i]] = u[n + f[i]] - n
            g = tuple(g)
            if g not in orb: orb.add(g); todo.append(g)
    S |= orb; sizes.append(len(orb))
S = sorted(S)
agree = lambda f, g: sum(a == b for a, b in zip(f, g))
print("orbits", sizes, "agreements", Counter(agree(f, g) for f in S for g in S if f < g))
classes = []
for f in S:
    for c in classes:
        if all(agree(f, g) == 0 for g in c): c.append(f); break
    else: classes.append([f])
print("classes", [len(c) for c in classes])
L = [[[next(s for s, f in enumerate(c) if f[i] == j) for j in range(n)] for i in range(n)] for c in classes]
T = C.net_from_squares(n, L)
C.stages("Todorov", n, T, 2, True)
C.stages("Todorov", n, T, 7)
print("common transversals:", len(C.transversals(n, L)[0]))

m, LS = C.squares("MOLS_14_4", 4)
S6 = C.net_from_squares(m, LS)
def prep(cl, L):
    lab = [tuple(int(c[x]) for c in cl) for x in range(n * n)]
    meet = {}
    for x, l in enumerate(lab):
        for i in range(6):
            for j in range(6):
                if i != j: meet[i, l[i], j, l[j]] = x
    cnt = [0] * (n * n)
    for t in C.transversals(n, L)[0]:
        for r, c in enumerate(t): cnt[r * n + c] += 1
    return lab, meet, cnt
A, mA, cA = prep(T, L)
B, mB, cB = prep(S6, LS)
print("points by number of transversals:", sorted(Counter(cA).items()), sorted(Counter(cB).items()))
def extend(s, p0, p1, q0, q1):
    f, lines, todo = {}, [dict() for _ in range(6)], [(p0, q0), (p1, q1)]
    while todo:
        x, y = todo.pop()
        if x in f:
            if f[x] != y: return None
            continue
        if cA[x] != cB[y]: return None
        f[x] = y
        for i in range(6):
            a, b = A[x][i], B[y][s[i]]
            if a in lines[i]:
                if lines[i][a] != b: return None
                continue
            for j in range(6):
                if j != i:
                    for c, d in lines[j].items(): todo.append((mA[i, a, j, c], mB[s[i], b, s[j], d]))
            lines[i][a] = b
    return f if len(set(f.values())) == n * n else None
w = min((v, k) for k, v in Counter(cA).items())[1]
p0 = cA.index(w)
far = lambda M, x, y: all(a != b for a, b in zip(M[x], M[y]))
cand = [x for x in range(n * n) if far(A, p0, x)]
fr = Counter(cA[x] for x in cand)
p1 = min(cand, key=lambda x: fr[cA[x]])
Q0 = [q for q in range(n * n) if cB[q] == cA[p0]]
found = 0
for s in permutations(range(6)):
    for q0 in Q0:
        for q1 in range(n * n):
            if cB[q1] == cA[p1] and far(B, q0, q1) and extend(s, p0, p1, q0, q1): found += 1
print("isomorphisms onto the net of the squares in SageMath (class permutations allowed):", found)
