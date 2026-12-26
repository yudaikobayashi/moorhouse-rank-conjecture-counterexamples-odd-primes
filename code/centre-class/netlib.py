"""Groups Z_p x| H and nets of difference matrices (own implementation)."""
import itertools
import numpy as np


class SemiDirect:
    """G = Z_p x| H, H additive abelian (tuples mod `mods`), h^-1 tau h = tau^theta(h).
    Element (h, z) <-> h tau^z, index hidx*p + z.  (h,z)(h',z') = (h+h', theta(h') z + z')."""

    def __init__(self, p, mods, theta):
        self.p = p
        self.mods = list(mods)
        self.H = list(itertools.product(*[range(m) for m in mods]))
        self.hidx = {h: k for k, h in enumerate(self.H)}
        self.th = [theta(h) % p for h in self.H]
        self.n = len(self.H) * p
        n, P = self.n, p
        hadd = np.array([[self.hidx[tuple((a + b) % m for a, b, m in zip(h1, h2, self.mods))]
                          for h2 in self.H] for h1 in self.H])
        self.mul = np.zeros((n, n), dtype=np.int64)
        for a in range(len(self.H)):
            for b in range(len(self.H)):
                for z in range(P):
                    for z2 in range(P):
                        self.mul[a * P + z, b * P + z2] = hadd[a, b] * P + (self.th[b] * z + z2) % P
        e = self.hidx[tuple(0 for _ in mods)] * P
        self.e = e
        self.inv = np.array([int(np.nonzero(self.mul[g] == e)[0][0]) for g in range(n)])
        # sanity: associativity, theta homomorphism
        rng = np.random.default_rng(1)
        for _ in range(2000):
            a, b, c = rng.integers(0, n, 3)
            assert self.mul[self.mul[a, b], c] == self.mul[a, self.mul[b, c]]
        tau = e + 1
        for k, h in enumerate(self.H):
            g = k * P
            # h^-1 tau h == tau^theta(h)
            assert self.mul[self.mul[self.inv[g], tau], g] == e + self.th[k]

    def elem(self, h, z):
        return self.hidx[tuple(h)] * self.p + (z % self.p)


def check_difference_matrix(G, rows):
    n = G.n
    for i, l in itertools.combinations(range(len(rows)), 2):
        q = G.mul[G.inv[rows[l]], rows[i]]
        if len(set(q.tolist())) != n:
            return False
    return True


class Net:
    """Classes 0..r-1 = rows, class r = infinity. Point (x, y) -> index x*n + y."""

    def __init__(self, G, rows):
        self.G, self.rows = G, [np.asarray(u) for u in rows]
        n = G.n
        self.n, self.r = n, len(rows)
        X = np.repeat(np.arange(n), n)
        Y = np.tile(np.arange(n), n)
        self.lab = [G.mul[Y, u[X]] for u in self.rows] + [X]

    def check(self):
        n = self.n
        for a, b in itertools.combinations(range(self.r + 1), 2):
            key = self.lab[a] * n + self.lab[b]
            if np.unique(key).size != n * n:
                return False
        return True

    def incidence(self, S):
        n = self.n
        A = np.zeros((n * n, n * len(S)), dtype=np.int64)
        pts = np.arange(n * n)
        for t, c in enumerate(S):
            A[pts, t * n + self.lab[c]] = 1
        return A
