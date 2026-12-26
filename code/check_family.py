"""Independent check of the section "The orders 2^m p" (Theorem 4, Theorem 5).

usage: python check_family.py m p [seed]

Builds nets of the family over G = Z_p x| Z_2^m from the formulas of the text,
checks the net axioms on the incidence matrix, computes rank_p of EVERY set of
classes by elimination, and compares with the formulas of Theorem 4.
G is realised as pairs (e, map z -> sz + t of Z_p); products are computed there.
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import sys, random
from itertools import combinations
import numpy as np

POLY = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011}

def rank_mod(A, p):
    A = np.array(A, dtype=np.int32) % p
    A = A[:, np.any(A, axis=0)]
    r = 0
    for c in range(A.shape[1]):
        if r == A.shape[0]:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        A[r, c:] = A[r, c:] * pow(int(A[r, c]), -1, p) % p
        rows = r + nz[nz > 0]
        rows = rows[A[rows, c] != 0]
        A[rows, c:] = (A[rows, c:] - np.outer(A[rows, c], A[r, c:])) % p
        r += 1
    return r

class Family:
    def __init__(self, m, p):
        self.m, self.p, self.q = m, p, 1 << m
        self.n = self.q * p
        # character eps of F_q: parity of the lowest bit
        self.eps = [(-1) ** (e & 1) for e in range(self.q)]
        self.elts = [(e, t) for e in range(self.q) for t in range(p)]
        self.index = {g: i for i, g in enumerate(self.elts)}

    def fmul(self, a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            if a >> self.m:
                a ^= POLY[self.m]
            b >>= 1
        return r

    # The element (e,t) acts on Z_p as z -> eps(e) z + t; product = composition.
    def mul(self, g, h):
        return (g[0] ^ h[0], (self.eps[g[0]] * h[1] + g[1]) % self.p)

    def inv(self, g):
        return (g[0], (-self.eps[g[0]] * g[1]) % self.p)

    def e_tau(self, e, z):               # the element e tau^z, tau = (0,1)
        return self.mul((e, 0), (0, z % self.p))

    def rows(self, mu, lam, k):
        """u_i(j,w) = (mu_i j) tau^{eps_i(j)(lam_i w + k_i(j))}"""
        U = []
        for i in range(len(mu)):
            U.append([self.e_tau(self.fmul(mu[i], j),
                                 self.eps[self.fmul(mu[i], j)] * (lam[i] * w + k[i][j]))
                      for j in range(self.q) for w in range(self.p)])
        return U

    def incidence(self, U):
        """rows: lines (class infinity last); columns: points (x,y)"""
        n, r = self.n, len(U)
        M = np.zeros(((r + 1) * n, n * n), dtype=np.int32)
        for x in range(n):
            for yi, y in enumerate(self.elts):
                P = x * n + yi
                for i in range(r):
                    M[i * n + self.index[self.mul(y, U[i][x])], P] = 1
                M[r * n + x, P] = 1
        return M

    def check_net(self, M):
        n = self.n
        k = M.shape[0] // n
        G = M @ M.T
        want = np.ones_like(G)
        for a in range(k):
            want[a * n:(a + 1) * n, a * n:(a + 1) * n] = n * np.eye(n, dtype=G.dtype)
        assert (G == want).all(), "net axioms fail"
        assert (M.sum(axis=0) == k).all()

    # ---- the numbers of Theorem 4, from its description only ----
    def sign(self, mu):
        return [[self.eps[self.fmul(a, j)] % self.p for j in range(self.q)] for a in mu]

    def in_span(self, v, S):
        return rank_mod(S + [v], self.p) == rank_mod(S, self.p)

    def lead(self, lam, idx):
        """solution of sum c = sum c lam = ... = 0 supported on idx: c_i = 1/prod(lam_i-lam_l)"""
        c = [0] * len(lam)
        for i in idx:
            d = 1
            for l in idx:
                if l != i:
                    d = d * (lam[i] - lam[l]) % self.p
            c[i] = pow(d, -1, self.p)
        return c

    def comb(self, c, k):
        return [sum(c[i] * k[i][j] for i in range(len(c))) % self.p for j in range(self.q)]

    def predict(self, mu, lam, k):
        p, S = self.p, self.sign(mu)
        R = range(4)
        c = [self.lead(lam, [l for l in R if l != i]) for i in R]
        s = [int(self.in_span(self.comb(c[i], k), [S[l] for l in R if l != i])) for i in R]
        # u1: dimension of {c in <c^(1),c^(2)> : sum c k in S_K}
        v = [self.comb(c[0], k), self.comb(c[1], k)]
        u1 = 2 - (rank_mod(S + v, p) - rank_mod(S, p))
        # u2: the criterion of Theorem 4(c)
        d, u2 = self.lead(lam, R), 0
        w = self.comb(d, k)
        if self.in_span(w, S):
            # coefficients a_i of w in the basis eps_i (orthogonal, squared length q)
            a = [sum(w[j] * S[i][j] for j in range(self.q)) * pow(self.q, -1, p) % p for i in R]
            one = all((sum(d[i] * lam[i] * k[i][j] - a[i] * lam[i] * S[i][j] for i in R)) % p == 0
                      for j in range(self.q))
            f = {sum(d[i] * k[i][j] ** 2 - 2 * a[i] * S[i][j] * k[i][j] for i in R) % p
                 for j in range(self.q)}
            u2 = int(one and len(f) == 1)
        return u1, u2, s

def dims(fam, M):
    n, k = fam.n, M.shape[0] // fam.n
    D = {}
    for size in range(1, k + 1):
        for C in combinations(range(k), size):
            rows = np.concatenate([np.arange(a * n, (a + 1) * n) for a in C])
            D[C] = size * n - rank_mod(M[rows], fam.p)
    return D

def compare(fam, mu, lam, k, name):
    M = fam.incidence(fam.rows(mu, lam, k))
    fam.check_net(M)
    D = dims(fam, M)
    u1, u2, s = fam.predict(mu, lam, k)
    for C, d in D.items():
        inf = 4 in C
        R = [i for i in C if i != 4]
        if len(R) <= 1:
            want = len(C) - 1
        elif len(R) == 2:
            want = 2 if inf else 1
        elif len(R) == 3:
            si = s[6 - sum(R)]
            want = 3 + 2 * si if inf else 2 + si
        else:
            want = 4 + 2 * u1 if inf else 3 + u1 + u2
        assert d == want, (name, C, d, want)
    # stages: which (subnet, class) violate dim N - dim N' <= size - 1 ?
    bad = {(C, i): D[C] - D[tuple(a for a in C if a != i)] - (len(C) - 1)
           for C in D if len(C) > 1 for i in C}
    bad = {key: v for key, v in bad.items() if v > 0}
    want_bad = {((0, 1, 2, 3, 4), i): 1 for i in range(4) if u1 == 2 and s[i] == 0}
    assert bad == want_bad, (name, bad, want_bad)
    n = fam.n
    F = (0, 1, 2, 3, 4)
    print(f"  {name:28s} u1={u1} u2={u2} s={s}  rank 5-net {5*n-D[F]}, omitting row 1..4: "
          f"{[4*n-D[tuple(a for a in F if a != i)] for i in range(4)]}, omitting inf: "
          f"{4*n-D[(0,1,2,3)]}; violations at rows {[i+1 for i in range(4) if (F,i) in bad]}",
          flush=True)
    return D

def main():
    m, p = int(sys.argv[1]), int(sys.argv[2])
    rnd = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    fam = Family(m, p)
    q, n = fam.q, fam.n
    print(f"m={m} p={p} n={n}: group Z_{p} x| Z_2^{m}, bound of the conjecture for k=5: {n-4}")
    zero = [0] * q
    def E(mu, i):
        return [fam.eps[fam.fmul(mu[i], j)] for j in range(q)]
    def lin(mu, co):
        return [sum(co[l] * E(mu, l)[j] for l in range(4)) % p for j in range(q)]
    mu, lam = [0, 1, 2, 3], [0, 1, 2, 3]
    compare(fam, mu, lam, [zero, E(mu, 3), zero, zero], "k_2 = eps_4")
    compare(fam, mu, lam, [zero] * 4, "k = 0")
    small = n >= 80
    for t in range(1 if small else 3):
        mu = rnd.sample(range(q), 4); lam = rnd.sample(range(p), 4)
        compare(fam, mu, lam, [[rnd.randrange(p) for _ in range(q)] for _ in range(4)], "k random")
        if small:
            break
        compare(fam, mu, lam, [lin(mu, [rnd.randrange(p) for _ in range(4)]) for _ in range(4)], "k_i random in S_K")
        h, g = [[rnd.randrange(p) for _ in range(q)] for _ in range(2)]
        compare(fam, mu, lam, [[(g[j] + lam[i] * h[j]) % p for j in range(q)] for i in range(4)], "k_i = g + lam_i h")
        k = [lin(mu, [rnd.randrange(p) for _ in range(4)]) for _ in range(3)]
        compare(fam, mu, lam, k + [[rnd.randrange(p) for _ in range(q)]], "k_4 random, others in S_K")
    # every pattern of violating rows (Theorem 4(d)): k_2 = a1 e1 + a3 e3 + a4 e4, k_1 = a2 e2
    if not small:
        for pat in [(1, 1, 1, 1), (1, 1, 0, 0), (0, 1, 0, 1), (1, 0, 1, 1)]:
            mu = rnd.sample(range(q), 4); lam = rnd.sample(range(p), 4)
            k = [lin(mu, [0, pat[1], 0, 0]), lin(mu, [pat[0], 0, pat[2], pat[3]]), zero, zero]
            compare(fam, mu, lam, k, f"pattern {pat}")
            assert fam.predict(mu, lam, k)[2] == [1 - a for a in pat]
    # Theorem 5: more rows
    r = min(q, p)
    if r >= 5:
        r = min(r, 6)
        mu, lam = list(range(r)), list(range(r))
        k = [E(mu, 3) if i == 1 else zero for i in range(r)]
        M = fam.incidence(fam.rows(mu, lam, k))
        fam.check_net(M)
        def rk(C):
            return rank_mod(M[np.concatenate([np.arange(a * n, (a + 1) * n) for a in C])], p)
        a, b = rk([0, 1, 2, 3, r]), rk([0, 1, 2, r])
        assert a - b == n - 5
        full = tuple(range(r + 1))
        d = [(r + 1) * n - rk(full)] + [r * n - rk([x for x in full if x != i]) for i in full]
        print(f"  extension: {r+1}-net of order {n} (axioms checked) contains the 5-net with ranks "
              f"{a}, {b}; dim N of the {r+1}-net {d[0]}, omitting each class {d[1:]}")
    print("  all comparisons agree")

main()
