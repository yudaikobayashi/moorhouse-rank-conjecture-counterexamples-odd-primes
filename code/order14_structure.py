"""Structure of the 6-net of order 14: class-preserving automorphisms and types of the non-trivial F_2-relations."""
from collections import Counter
from itertools import product
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_known_nets as C

n, L = C.squares("MOLS_14_4", 4)
cl = [[int(x) for x in c] for c in C.net_from_squares(n, L)]
k, P = 6, range(n * n)
lab = [tuple(c[x] for c in cl) for x in P]
meet = {(i, a, j, b): x for x in P for i, a in enumerate(lab[x]) for j, b in enumerate(lab[x]) if i != j}

def extend(p0, p1, q0, q1):
    """the class-preserving automorphism with p0->q0, p1->q1 (p0, p1 not collinear), or None"""
    f, todo, lines = {}, [(p0, q0), (p1, q1)], [dict() for _ in range(k)]
    while todo:
        x, y = todo.pop()
        if x in f:
            if f[x] != y: return None
            continue
        f[x] = y
        for i in range(k):
            a, b = lab[x][i], lab[y][i]
            if a in lines[i]:
                if lines[i][a] != b: return None
                continue
            for j in range(k):
                if j != i:
                    for c, d in lines[j].items():
                        todo.append((meet[i, a, j, c], meet[i, b, j, d]))
            lines[i][a] = b
    if len(f) < n * n or len(set(f.values())) < n * n: return None
    return f

p0 = 0
p1 = next(x for x in P if all(a != b for a, b in zip(lab[0], lab[x])))
A = [f for q0 in P for q1 in P if all(a != b for a, b in zip(lab[q0], lab[q1])) for f in [extend(p0, p1, q0, q1)] if f]
def order(f):
    g, m = f, 1
    while any(g[x] != x for x in P):
        g = {x: f[g[x]] for x in P}; m += 1
    return m
print("class-preserving automorphisms:", len(A), Counter((order(f), sum(f[x] == x for x in P)) for f in A), "(order, fixed points)")

# relations: null space over F_2 of points x lines
rows = [sum(1 << (i * n + lab[x][i]) for i in range(k)) for x in P]
piv = {}
for v in rows:
    for h in piv:
        if v >> h & 1: v ^= piv[h]
    if v:
        h = v.bit_length() - 1
        for g in piv:
            if piv[g] >> h & 1: piv[g] ^= v
        piv[h] = v
free = [j for j in range(k * n) if j not in piv]
N = [1 << j | sum(1 << h for h in piv if piv[h] >> j & 1) for j in free]
print("dim N =", len(N))
full = (1 << n) - 1
triv = [full | full << n * i for i in range(1, k)]
def reduce_(B, v):
    for b in B:
        v = min(v, v ^ b)
    return v
B = []
for t in triv: B.append(reduce_(B, t))
comp = []
for v in N:
    w = reduce_(B, v)
    if w: B.append(w); comp.append(v)
print("dimension modulo the trivial relations:", len(comp))
types, odd, cur = Counter(), 0, 0
for g in range(1, 1 << len(comp)):                 # Gray code
    cur ^= comp[(g & -g).bit_length() - 1]
    w = [bin(cur >> n * i & full).count("1") for i in range(k)]
    odd += any(x % 2 for x in w)
    best = None                                    # complement an even number of classes: smallest total weight
    for e in product((0, 1), repeat=k):
        if sum(e) % 2 == 0:
            t = tuple(sorted(n - x if c else x for x, c in zip(w, e)))
            if best is None or (sum(t), t) < (sum(best), best): best = t
    types[best] += 1
print("relations with an odd weight:", odd)
for t, c in sorted(types.items(), key=lambda z: (sum(z[0]), z[0])): print("  type", t, ":", c)
