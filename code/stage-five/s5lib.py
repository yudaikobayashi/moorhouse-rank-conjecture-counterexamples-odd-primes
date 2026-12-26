# Library for the recheck of the stage-5 note. Written from the definitions only.
# Groups G = Z_p x| H with H = Z_2^s (bits), h^{-1} tau h = tau^{theta(h)}, theta(h) = -1 iff bit `sbit` of h is set
# (trivial action if sbit is None). Elements are pairs (h, z), stored as integers h*p + z.
# (h, a)(h', b) = (h xor h', theta(h') a + b): this is h tau^a h' tau^b = h h' tau^{theta(h') a + b}.
import numpy as np


class Group:
    def __init__(self, p, s, sbit):
        self.p, self.s = p, s
        self.m = 1 << s
        self.n = self.m * p
        self.theta = [(-1 if (sbit is not None and (h >> sbit) & 1) else 1) for h in range(self.m)]
        n = self.n
        self.mul = np.zeros((n, n), dtype=np.int64)
        for g in range(n):
            h, a = divmod(g, p)
            for g2 in range(n):
                h2, b = divmod(g2, p)
                self.mul[g, g2] = (h ^ h2) * p + (self.theta[h2] * a + b) % p
        self.e = 0
        self.inv = np.array([int(np.nonzero(self.mul[g] == 0)[0][0]) for g in range(n)])
        # checks: associativity, identity, tau conjugation
        M = self.mul
        assert all(M[0, g] == g == M[g, 0] for g in range(n))
        assert (M[M[:, :, None], np.arange(n)[None, None, :]] == M[np.arange(n)[:, None, None], M[None, :, :]]).all()
        tau = 1
        for h in range(self.m):
            hh = h * p
            assert M[M[self.inv[hh], tau], hh] == (self.theta[h] % p)

    def hpart(self, g):
        return g // self.p

    def zpart(self, g):
        return g % self.p

    def eps(self, g):       # theta of the H-part, as +-1
        return self.theta[g // self.p]


def is_difference_matrix(G, rows):
    """rows: list of integer arrays of length n (maps X -> G)."""
    for i in range(len(rows)):
        for l in range(i):
            d = G.mul[G.inv[rows[l]], rows[i]]
            if len(set(d.tolist())) != G.n:
                return False
    return True


def rank_mod(M, p):
    """Rank over F_p of an integer matrix (Gaussian elimination)."""
    A = (M % p).astype(np.int64).T.copy() if M.shape[0] < M.shape[1] else (M % p).astype(np.int64).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r == rows:
            break
        piv = np.nonzero(A[r:, c])[0]
        if len(piv) == 0:
            continue
        pr = r + piv[0]
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        nz = np.nonzero(A[:, c])[0]
        nz = nz[nz != r]
        if len(nz):
            A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % p
        r += 1
    return r


def nullspace_mod(A, p):
    """Basis (rows) of {v : A v = 0} over F_p."""
    A = (A % p).astype(np.int64).copy()
    rows, cols = A.shape
    pivcols = []
    r = 0
    for c in range(cols):
        if r == rows:
            break
        piv = np.nonzero(A[r:, c])[0]
        if len(piv) == 0:
            continue
        pr = r + piv[0]
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        nz = np.nonzero(A[:, c])[0]
        nz = nz[nz != r]
        if len(nz):
            A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % p
        pivcols.append(c)
        r += 1
    free = [c for c in range(cols) if c not in pivcols]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.int64)
        v[f] = 1
        for k, pc in enumerate(pivcols):
            v[pc] = (-A[k, f]) % p
        basis.append(v)
    return np.array(basis, dtype=np.int64).reshape(len(basis), cols)


def incidence(G, rows):
    """Incidence matrix (lines x points) of the net with the given rows and the class inf.
    Point (x, y) -> index x*n + y. Line of class l: label y u_l(x); class inf (index len(rows)): x."""
    n = G.n
    r = len(rows)
    L = np.zeros(((r + 1) * n, n * n), dtype=np.int64)
    ys = np.arange(n)
    for x in range(n):
        pts = x * n + ys
        for l in range(r):
            L[l * n + G.mul[ys, rows[l][x]], pts] = 1
        L[r * n + x, pts] = 1
    return L


def net_axioms(G, L, k):
    n = G.n
    for a in range(k):
        assert (L[a * n:(a + 1) * n].sum(axis=0) == 1).all()       # each class partitions the points
        for b in range(a):
            assert ((L[a * n:(a + 1) * n] @ L[b * n:(b + 1) * n].T) == 1).all()


def dim_rel(G, L, classes, p):
    """d(classes) = (number of lines) - rank_p."""
    n = G.n
    idx = np.concatenate([np.arange(c * n, (c + 1) * n) for c in classes])
    M = L[idx]
    return len(idx) - rank_mod(M, p)


def criterion(G, rows, p):
    """For four rows (d = 2): the space U = {c : sum c = 0, sum c_l beta_l in span(eps_m)} and, for each row i,
    whether condition (b) of Theorem 5 holds with t_i != 0.  Returns (dimU, has_weight2, crit list, eps_independent)."""
    r = len(rows)
    n = G.n
    eps = np.array([[G.eps(int(g)) for g in row] for row in rows]) % p           # r x n
    b = np.array([[G.zpart(int(g)) for g in row] for row in rows])
    beta = (np.array([[G.eps(int(g)) for g in row] for row in rows]) * b) % p    # beta_l = eps_l b_l
    eps_indep = rank_mod(eps, p) == r
    # unknowns (c_1..c_r, c'_1..c'_r): sum c_l beta_l(x) + sum c'_m eps_m(x) = 0, sum c_l = 0
    A = np.zeros((n + 1, 2 * r), dtype=np.int64)
    A[:n, :r] = beta.T
    A[:n, r:] = eps.T
    A[n, :r] = 1
    N = nullspace_mod(A, p)
    Cs = N[:, :r] if len(N) else np.zeros((0, r), dtype=np.int64)
    dimU = rank_mod(Cs, p) if len(N) else 0
    # enumerate U
    import itertools
    vecs = []
    for coef in itertools.product(range(p), repeat=len(N)):
        v = (np.array(coef) @ N) % p if len(N) else np.zeros(2 * r, dtype=np.int64)
        vecs.append(v)
    has_w2 = any(np.count_nonzero(v[:r]) == 2 for v in vecs)
    crit = []
    for i in range(r):
        ok = False
        if dimU == 2 and not has_w2:
            # element of degree <= 1 with c_i = 0 and c != 0: its i-component is the constant c'_i
            for v in vecs:
                if v[i] == 0 and np.count_nonzero(v[:r]) > 0:
                    ok = v[r + i] % p != 0
                    break
        crit.append(ok)
    return dimU, has_w2, crit, eps_indep


def stage_data(G, rows, p):
    """Dimensions from the incidence matrix: d(K+inf), d(T_i+inf), d(K), d(T_i)."""
    r = len(rows)
    L = incidence(G, rows)
    net_axioms(G, L, r + 1)
    K = list(range(r))
    inf = r
    dKi = dim_rel(G, L, K + [inf], p)
    dK = dim_rel(G, L, K, p)
    dTi = [dim_rel(G, L, [l for l in K if l != i] + [inf], p) for i in K]
    dT = [dim_rel(G, L, [l for l in K if l != i], p) for i in K]
    return dKi, dTi, dK, dT
