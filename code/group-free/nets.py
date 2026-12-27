"""Nets, incidence matrices and the stages of Moorhouse's inequality (written from the definitions).

A net is given as a list of classes; a class is a list of n lines; a line is a list of n points (integers).
d(S) = dim of the space of F_p-relations of the set S of classes = |S| n - rank_p(S).
Stage (K, i): d(K) - d(K - i) <= |K| - 1.
"""
from itertools import combinations
import numpy as np
import ff


def check_net(classes, n):
    """Net axioms: every class partitions the n^2 points into n lines of n points;
    two lines of different classes meet in exactly one point."""
    npts = n * n
    for C in classes:
        assert len(C) == n and all(len(L) == n for L in C)
        assert sorted(q for L in C for q in L) == list(range(npts))
    sets = [[set(L) for L in C] for C in classes]
    for a, b in combinations(range(len(classes)), 2):
        for L in sets[a]:
            for M in sets[b]:
                assert len(L & M) == 1
    return True


def incidence(classes, n, which=None):
    """Points x lines 0/1 matrix of the classes in `which` (all by default)."""
    which = range(len(classes)) if which is None else which
    A = np.zeros((n * n, n * len(list(which))), dtype=np.int64)
    for k, c in enumerate(which):
        for l, L in enumerate(classes[c]):
            A[L, k * n + l] = 1
    return A


def all_d(classes, n, p):
    """d(S) for every set S of classes, from one null space of the full incidence matrix:
    d(S) = dim {relations vanishing on the classes outside S}."""
    k = len(classes)
    N = ff.nullspace(incidence(classes, n), p)
    D = len(N)
    d = {}
    for size in range(k + 1):
        for S in combinations(range(k), size):
            out = [c * n + l for c in range(k) if c not in S for l in range(n)]
            d[S] = D - (ff.rank(N[:, out], p) if out and D else 0)
    return d


def d_direct(classes, n, p, S):
    """d(S) from the incidence matrix of S alone."""
    return len(S) * n - ff.rank(incidence(classes, n, S), p)


def stages(d, k):
    """All pairs (K, i), |K| >= 2, with their excess d(K) - d(K - i) - (|K| - 1)."""
    out = []
    for K in d:
        if len(K) < 2:
            continue
        for i in K:
            T = tuple(c for c in K if c != i)
            out.append((K, i, d[K] - d[T] - (len(K) - 1)))
    return out


def report(name, classes, n, p, labels=None, direct=()):
    k = len(classes)
    labels = labels or [str(c) for c in range(k)]
    d = all_d(classes, n, p)
    for S in direct:
        assert d_direct(classes, n, p, S) == d[S], (S,)
    st = stages(d, k)
    bad = [(K, i, e) for (K, i, e) in st if e > 0]
    full = tuple(range(k))
    print("%s, p = %d: d(all %d classes) = %d, rank_p = %d; pairs (K, i) tested: %d; largest excess %d; violating pairs: %d"
          % (name, p, k, d[full], k * n - d[full], len(st), max(e for _, _, e in st), len(bad)))
    for K, i, e in bad:
        print("    violation: classes {%s}, omitted class %s, excess %d" % (", ".join(labels[c] for c in K), labels[i], e))
    return d


def dm_net(rows, mul, G):
    """Net of a difference matrix: points (x, y), x a column, y in G; the line of (x, y) in the class of row u
    has the label y*u(x); the last class ("centre class") has the lines x = const."""
    n = len(G)
    idx = {g: k for k, g in enumerate(G)}
    classes = []
    for u in rows:
        C = [[] for _ in range(n)]
        for x in range(n):
            for yk, y in enumerate(G):
                C[idx[mul(y, u[x])]].append(x * n + yk)
        classes.append(C)
    classes.append([[x * n + yk for yk in range(n)] for x in range(n)])
    return classes


def is_difference_matrix(rows, mul, inv, G):
    """x -> u_l(x)^{-1} u_i(x) is a bijection onto G for all i != l."""
    for i in range(len(rows)):
        for l in range(len(rows)):
            if i != l:
                if len({mul(inv(rows[l][x]), rows[i][x]) for x in range(len(G))}) != len(G):
                    return False
    return True
