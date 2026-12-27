# Nets of difference matrices over G = Z_p x| E, E the additive group of a
# finite ring R (a field F_q or a Galois ring), acting on Z_p through an
# additive character theta : E -> mu_d < F_p^*.
#
#   G = { e tau^z },  e^{-1} tau e = tau^{theta(e)},
#   (e, a)(e', b) = (e + e', theta(e') a + b)
#   rows u_i(j, w) = (mu_i j) tau^{theta_i(j) (lam_i w + k_i(j))},  theta_i(j) = theta(mu_i j)
#
# Two independent computations:
#   (I)  relation spaces from the incidence matrix (functions on lines);
#   (II) the spaces Lambda_a(K) of polynomial tuples (principal block), a mod d.
import itertools, sys
import numpy as np


# ---------- linear algebra mod p ----------
def rref(M, p):
    """Row-reduce M mod p (in place copy). Returns (R, pivot_columns)."""
    A = np.array(M, dtype=np.int64) % p
    rows, cols = A.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy()
        col[r] = 0
        idx = np.nonzero(col)[0]
        if idx.size:
            A[idx] = (A[idx] - np.outer(col[idx], A[r])) % p
        piv.append(c)
        r += 1
    return A[:r], piv


def rank(M, p):
    if M.size == 0:
        return 0
    return len(rref(M, p)[1])


def nullspace(M, p):
    """Basis (rows) of {v : M v = 0} mod p."""
    M = np.array(M, dtype=np.int64) % p
    cols = M.shape[1]
    R, piv = rref(M, p)
    free = [c for c in range(cols) if c not in set(piv)]
    B = np.zeros((len(free), cols), dtype=np.int64)
    for t, f in enumerate(free):
        B[t, f] = 1
        for r_, pc in enumerate(piv):
            B[t, pc] = (-R[r_, f]) % p
    return B


# ---------- rings ----------
class Ring:
    """Z_M[x]/(f), f monic of degree m given by low coefficients (f = x^m + sum fl[i] x^i)."""

    def __init__(self, M, fl):
        self.M, self.m, self.fl = M, len(fl), fl
        self.elems = list(itertools.product(range(M), repeat=self.m))
        self.idx = {e: t for t, e in enumerate(self.elems)}
        self.q = len(self.elems)

    def add(self, a, b):
        return self.idx[tuple((x + y) % self.M for x, y in zip(self.elems[a], self.elems[b]))]

    def neg(self, a):
        return self.idx[tuple((-x) % self.M for x in self.elems[a])]

    def mul(self, a, b):
        A, B, m, M = self.elems[a], self.elems[b], self.m, self.M
        prod = [0] * (2 * m - 1)
        for i, x in enumerate(A):
            for j, y in enumerate(B):
                prod[i + j] += x * y
        for t in range(2 * m - 2, m - 1, -1):
            c = prod[t]
            prod[t] = 0
            for i in range(m):
                prod[t - m + i] -= c * self.fl[i]
        return self.idx[tuple(x % M for x in prod[:m])]

    def is_unit(self, a):
        return any(self.mul(a, b) == self.idx[(1,) + (0,) * (self.m - 1)] for b in range(self.q))

    def c0(self, a):
        return self.elems[a][0]


RINGS = {
    'F4': (2, [1, 1]),            # x^2 + x + 1 over Z_2
    'F8': (2, [1, 1, 0]),         # x^3 + x + 1
    'F16': (2, [1, 1, 0, 0]),     # x^4 + x + 1
    'F9': (3, [1, 0]),            # x^2 + 1 over Z_3
    'F27': (3, [1, 2, 0]),        # x^3 + 2x + 1
    'F25': (5, [2, 0]),           # x^2 + 2 over Z_5
    'GR42': (4, [1, 1]),          # Galois ring Z_4[x]/(x^2+x+1), 16 elements
    'GR43': (4, [3, 1, 2]),       # Z_4[x]/(x^3+2x^2+x+3), 64 elements
    'GR44': (4, [1, 1, 0, 0]),    # Z_4[x]/(x^4+x+1), 256 elements
    'F3': (3, [0]), 'F5': (5, [0]), 'F7': (7, [0]), 'F2': (2, [0]),
}


def element_of_order(d, p):
    for g in range(2, p):
        if pow(g, d, p) == 1 and all(pow(g, e, p) != 1 for e in range(1, d)):
            return g
    if d == 1:
        return 1
    raise ValueError('no element of order %d mod %d' % (d, p))


class Family:
    def __init__(self, ring, p, mus, lams, ks, trivial_action=False):
        """mus: ring element indices with unit differences; lams: distinct in F_p;
        ks: list of length-q integer lists (functions V -> F_p)."""
        self.R = R = Ring(*RINGS[ring])
        self.p, self.q, self.n = p, R.q, R.q * p
        self.d = 1 if trivial_action else R.M
        self.zeta = element_of_order(self.d, p)
        self.r = len(mus)
        self.mus, self.lams, self.ks = mus, lams, ks
        for a, b in itertools.combinations(mus, 2):
            assert R.is_unit(R.add(a, R.neg(b))), 'mu differences must be units'
        assert len(set(l % p for l in lams)) == len(lams)
        # theta exponent of e: c0(e) mod d
        self.th = [pow(self.zeta, R.c0(e) % self.d, p) if self.d > 1 else 1 for e in range(R.q)]
        self.muj = [[R.mul(mu, j) for j in range(R.q)] for mu in mus]
        self.thi = [[self.th[self.muj[i][j]] for j in range(R.q)] for i in range(self.r)]

    # ----- (II) polynomial spaces -----
    def lam_basis(self, a, maxdeg=None):
        """Basis of Lambda_a(all rows), columns (i, t), t = 0..maxdeg."""
        p, q, r = self.p, self.q, self.r
        D = p - 1 if maxdeg is None else maxdeg
        z = np.arange(p).reshape(p, 1)
        w = np.arange(p).reshape(1, p)
        blocks = []
        for j in range(q):
            cols = []
            for i in range(r):
                th = self.thi[i][j]
                arg = (th * (z + self.lams[i] * w + self.ks[i][j])) % p  # p x p
                coef = pow(th, a, p)
                pw = np.ones_like(arg)
                for t in range(D + 1):
                    cols.append(((coef * pw) % p).reshape(-1))
                    pw = (pw * arg) % p
            blocks.append(np.stack(cols, axis=1))
        M = np.concatenate(blocks, axis=0)
        return nullspace(M, p), D + 1

    def lam_dims(self):
        """dims[a][K] = dim Lambda_a(K), dimo[K] = dim (Lambda_1(K) with degrees <= p-2),
        for every subset K (bitmask) of the rows."""
        p, r = self.p, self.r
        dims = []
        for a in range(self.d):
            B, w = self.lam_basis(a)
            dims.append(self._restrict(B, w))
        B, w = self.lam_basis(1 % self.d, p - 2)
        dimo = self._restrict(B, w)
        return dims, dimo

    def _restrict(self, B, w):
        p, r = self.p, self.r
        out = {}
        for K in range(1 << r):
            outside = [i * w + t for i in range(r) if not (K >> i) & 1 for t in range(w)]
            if B.shape[0] == 0:
                out[K] = 0
            elif not outside:
                out[K] = B.shape[0]
            else:
                out[K] = B.shape[0] - rank(B[:, outside], p)
        return out

    # ----- (I) incidence matrix -----
    def gmul(self, g, h):
        (e, a), (e2, b) = g, h
        return (self.R.add(e, e2), (self.th[e2] * a + b) % self.p)

    def rows_u(self):
        p, q = self.p, self.q
        U = []
        for i in range(self.r):
            u = {}
            for j in range(q):
                for w in range(p):
                    u[(j, w)] = (self.muj[i][j], (self.thi[i][j] * (self.lams[i] * w + self.ks[i][j])) % p)
            U.append(u)
        return U

    def check_difference_matrix(self):
        U = self.rows_u()
        G = [(e, z) for e in range(self.q) for z in range(self.p)]
        inv = {}
        for g in G:
            for h in G:
                if self.gmul(g, h) == (self.R.idx[(0,) * self.R.m], 0):
                    inv[g] = h
        for i, l in itertools.combinations(range(self.r), 2):
            vals = {self.gmul(inv[U[l][x]], U[i][x]) for x in U[i]}
            assert len(vals) == self.n, 'not a difference matrix'
        return True

    def incidence_relations(self):
        """Null space of the incidence matrix (points x lines), classes 0..r-1 rows, r = infinity.
        Returns basis B (rows; columns class*n + label) of all relations of the (r+1)-net."""
        p, q, n, r = self.p, self.q, self.n, self.r
        U = self.rows_u()
        G = [(e, z) for e in range(q) for z in range(p)]
        gi = {g: t for t, g in enumerate(G)}
        X = [(j, w) for j in range(q) for w in range(p)]
        xi = {x: t for t, x in enumerate(X)}
        # line-by-point matrix L (lines as rows); relations = left null space
        L = np.zeros(((r + 1) * n, n * n), dtype=np.int64)
        for x in X:
            for y in G:
                pt = xi[x] * n + gi[y]
                for i in range(r):
                    L[i * n + gi[self.gmul(y, U[i][x])], pt] = 1
                L[r * n + xi[x], pt] = 1
        assert (L.sum(axis=1) == n).all()
        # net axiom: lines of different classes meet once
        for i in range(r + 1):
            for l in range(i + 1, r + 1):
                Pm = L[i * n:(i + 1) * n] @ L[l * n:(l + 1) * n].T
                assert (Pm == 1).all(), 'net axiom fails'
        return left_nullspace(L, p)


def left_nullspace(L, p):
    """Basis of {v : v L = 0} mod p, via elimination on [L | I]."""
    rows, cols = L.shape
    A = np.concatenate([L % p, np.eye(rows, dtype=np.int64)], axis=1)
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[r + 1:, c]
        idx = np.nonzero(col)[0]
        if idx.size:
            A[r + 1 + idx] = (A[r + 1 + idx] - np.outer(col[idx], A[r])) % p
        r += 1
    return A[r:, cols:]


def subset_dims(B, nclasses, n, p):
    """d[K] for all bitmasks K of classes: dim of relations supported on K."""
    out = {}
    for K in range(1 << nclasses):
        outside = [c * n + t for c in range(nclasses) if not (K >> c) & 1 for t in range(n)]
        if B.shape[0] == 0:
            out[K] = 0
        elif not outside:
            out[K] = B.shape[0]
        else:
            out[K] = B.shape[0] - rank(B[:, outside], p)
    return out


def bits(K):
    return [i for i in range(K.bit_length()) if (K >> i) & 1]


def stage_report(dK, dKinf, r):
    """dK[K], dKinf[K]: dims for row sets without / with infinity.
    Returns list of violations (K, i, with_inf, inc, allowed) and max excess."""
    viol = []
    mx = -99
    for K in range(1, 1 << r):
        rr = bin(K).count('1')
        for i in bits(K):
            T = K & ~(1 << i)
            inc = dK[K] - dK[T]
            e = inc - (rr - 1)
            if rr >= 2:
                mx = max(mx, e)
            if e > 0:
                viol.append((K, i, False, inc, rr - 1))
            inc = dKinf[K] - dKinf[T]
            e = inc - rr
            mx = max(mx, e)
            if e > 0:
                viol.append((K, i, True, inc, rr))
        inc = dKinf[K] - dK[K]
        if inc - rr > 0:
            viol.append((K, 'inf', True, inc, rr))
    return viol, mx


def predicted_dims(fam):
    """From the polynomial spaces: d(K) (principal block only!) and d(K u inf)."""
    dims, dimo = fam.lam_dims()
    r = fam.r
    dK, dKinf = {}, {}
    for K in range(1 << r):
        rr = bin(K).count('1')
        dK[K] = sum(dims[a][K] for a in range(fam.d))
        dKinf[K] = dK[K] + rr + dimo[K] - dims[0][K] if rr else 0
    return dK, dKinf, dims, dimo
