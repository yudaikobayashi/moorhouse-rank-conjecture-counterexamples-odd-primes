# Second recheck: groups Z_p x| E, difference matrices, nets, and the quantities of Theorems 1-3.
# Written from the definitions of the note; imports only lin2.py.
import itertools
import numpy as np
from lin2 import rref, rank, nullspace


class Group:
    """G = Z_p x| E, E abelian (additive table eadd), element index g = e*p + z <-> e tau^z,
    (e, z)(e', z') = (e + e', theta(e') z + z'), so e^{-1} tau e = tau^{theta(e)}."""

    def __init__(self, p, eadd, theta):
        self.p = p
        self.eadd = np.array(eadd)
        self.theta = [int(t) % p for t in theta]
        self.m = len(theta)
        self.n = self.m * p
        n, m = self.n, self.m
        mult = np.zeros((n, n), dtype=np.int64)
        for e in range(m):
            for z in range(p):
                for e2 in range(m):
                    for z2 in range(p):
                        mult[e * p + z, e2 * p + z2] = self.eadd[e, e2] * p + (self.theta[e2] * z + z2) % p
        self.mult = mult
        self.inv = [int(np.flatnonzero(mult[g] == 0)[0]) for g in range(n)]
        # checks: group, theta a homomorphism, conjugation rule
        assert all((mult[mult[a], :] == mult[a][mult]).all() for a in range(n))
        for e in range(m):
            for e2 in range(m):
                assert self.theta[self.eadd[e, e2]] == self.theta[e] * self.theta[e2] % p
            g = e * p
            assert mult[mult[self.inv[g], 1], g] == (self.theta[e] % p)  # e^-1 tau e = tau^theta(e)
        th = set(self.theta)
        self.d = len(th)  # image of theta is a subgroup of F_p^*, its order is the order of theta
        self.C = [e * p for e in range(m) if self.theta[e] == 1]  # C = ker theta, as elements of G
        # generators of G
        gens = [1]
        while len(self.closure(gens)) < n:
            for e in range(m):
                if e * p not in self.closure(gens):
                    gens.append(e * p)
                    break
        self.gens = gens

    def closure(self, gens):
        S = {0}
        frontier = [0]
        while frontier:
            new = []
            for g in frontier:
                for s in gens:
                    h = int(self.mult[g, s])
                    if h not in S:
                        S.add(h)
                        new.append(h)
            frontier = new
        return S

    def split(self, g):
        return g // self.p, g % self.p


def is_dm(G, U):
    M, inv, n = G.mult, G.inv, G.n
    for i, l in itertools.permutations(range(len(U)), 2):
        if len(set(int(M[inv[U[l][x]], U[i][x]]) for x in range(n))) != n:
            return False
    return True


def family_rows(G, Radd_idx, Rmul, mus, lams, ks):
    """Rows of section 4: X = R x F, x = j*p + w, u_i(j, w) = (mu_i j) tau^{theta(mu_i j)(lam_i w + k_i(j))}.
    R is identified with E (same indices); Rmul is the ring multiplication table."""
    p, m = G.p, G.m
    U = []
    for mu, lam, k in zip(mus, lams, ks):
        row = []
        for j in range(m):
            e = Rmul[mu][j]
            th = G.theta[e]
            for w in range(p):
                row.append(e * p + th * (lam * w + k[j]) % p)
        U.append(row)
    return U


def extend_rows(G, U, rng, node_limit=200000, tries=50):
    """Random DFS for one more row u with x -> u_l(x)^{-1} u(x) bijective for all l, and u bijective."""
    n, M, inv = G.n, G.mult, G.inv
    Uinv = [[inv[r[x]] for x in range(n)] for r in U]
    for _ in range(tries):
        used = [set() for _ in range(len(U) + 1)]
        u = [None] * n
        nodes = [0]
        order = list(rng.permutation(n))

        def rec(t):
            if t == n:
                return True
            nodes[0] += 1
            if nodes[0] > node_limit:
                return False
            x = order[t]
            for g in rng.permutation(n):
                g = int(g)
                if g in used[-1]:
                    continue
                ds = [int(M[Uinv[l][x], g]) for l in range(len(U))]
                if any(ds[l] in used[l] for l in range(len(U))):
                    continue
                for l in range(len(U)):
                    used[l].add(ds[l])
                used[-1].add(g)
                u[x] = g
                if rec(t + 1):
                    return True
                for l in range(len(U)):
                    used[l].discard(ds[l])
                used[-1].discard(g)
            return False

        import sys
        sys.setrecursionlimit(10000)
        if rec(0):
            return u
    return None


class Net:
    """Classes 0..R-1 are the rows, class R is infinity. Point (x, y) -> x*n + y."""

    def __init__(self, G, U):
        self.G, self.U = G, [list(map(int, r)) for r in U]
        n = G.n
        self.R = len(U)
        lab = np.zeros((self.R + 1, n * n), dtype=np.int64)
        X = np.repeat(np.arange(n), n)
        Y = np.tile(np.arange(n), n)
        for c in range(self.R):
            lab[c] = G.mult[Y, np.array(self.U[c])[X]]
        lab[self.R] = X
        self.lab = lab
        self.INF = self.R

    def axioms(self):
        n = self.G.n
        ok = True
        for c in range(self.R + 1):
            ok &= bool((np.bincount(self.lab[c], minlength=n) == n).all())
        for a, b in itertools.combinations(range(self.R + 1), 2):
            cnt = np.zeros((n, n), dtype=np.int64)
            np.add.at(cnt, (self.lab[a], self.lab[b]), 1)
            ok &= bool((cnt == 1).all())
        return ok

    def incidence(self, classes):
        n = self.G.n
        A = np.zeros((n * n, n * len(classes)), dtype=np.int64)
        for t, c in enumerate(classes):
            A[np.arange(n * n), t * n + self.lab[c]] = 1
        return A

    def relations(self, classes):
        """Basis of the relation space (rows; block t = function on the lines of classes[t])."""
        return nullspace(self.incidence(classes), self.G.p)


def Lambda(G, U, K, a, degcut=False):
    """Basis of Lambda_a(K) as tuples of functions phi_t on F (index t*p + z):
    sum_t theta_t(x)^a phi_t(theta_t(x) z + b_t(x)) = 0 for all x, z. degcut: also sum_z phi_t(z) = 0."""
    p, n = G.p, G.n
    r = len(K)
    A = np.zeros((n * p + (r if degcut else 0), r * p), dtype=np.int64)
    for x in range(n):
        for t, i in enumerate(K):
            h, b = G.split(U[i][x])
            th = G.theta[h]
            c = pow(th, a, p)
            for z in range(p):
                A[x * p + z, t * p + (th * z + b) % p] += c
    if degcut:
        for t in range(r):
            A[n * p + t, t * p:(t + 1) * p] = 1
    return nullspace(A % p, p)


def h1(G, B):
    """dim H^1(G, N) for N = row space of B (vectors of length r*n, block t = function on G),
    G acting by (rho(g) f)_t(y) = f_t(g^{-1} y). Computed from crossed homomorphisms on generators."""
    p, n = G.p, G.n
    if B.shape[0] == 0:
        return 0
    R, piv = rref(B, p)
    D = R.shape[0]
    L = R.shape[1]
    r = L // n

    def act(g):
        perm = G.mult[G.inv[g]]  # y -> g^{-1} y
        idx = np.concatenate([t * n + perm for t in range(r)])
        V = R[:, idx]  # row k = rho(g) R_k
        Cg = V[:, piv] % p
        assert ((Cg @ R - V) % p == 0).all(), "N not G-stable"
        return Cg.T % p  # column convention

    S = G.gens
    A = {s: act(s) for s in S}
    # BFS: c(g s) = c(g) + A_g c(s); A_g built along the way
    s_cols = len(S) * D
    Lg = {0: np.zeros((D, s_cols), dtype=np.int64)}
    Ag = {0: np.eye(D, dtype=np.int64)}
    cons = []
    frontier = [0]
    while frontier:
        new = []
        for g in frontier:
            for k, s in enumerate(S):
                h = int(G.mult[g, s])
                E = np.zeros((D, s_cols), dtype=np.int64)
                E[:, k * D:(k + 1) * D] = Ag[g]
                cand = (Lg[g] + E) % p
                if h not in Lg:
                    Lg[h] = cand
                    Ag[h] = Ag[g] @ A[s] % p
                    new.append(h)
                else:
                    cons.append((cand - Lg[h]) % p)
        frontier = new
    # sanity: Ag agrees with direct action
    for g in list(Ag)[:5]:
        assert ((Ag[g] - act(g)) % p == 0).all()
    dimZ = s_cols - (rank(np.vstack(cons), p) if cons else 0)
    fix = np.vstack([(A[s] - np.eye(D, dtype=np.int64)) % p for s in S])
    dimNG = D - rank(fix, p)
    dimB = D - dimNG
    return dimZ - dimB


def eC_part(G, B, r):
    """(1 - e_C) applied to the rows of B."""
    p, n = G.p, G.n
    out = np.zeros_like(B)
    for c in G.C:
        perm = G.mult[G.inv[c]]
        idx = np.concatenate([t * n + perm for t in range(r)])
        out = (out + B[:, idx]) % p
    invC = pow(len(G.C), p - 2, p)
    return (B - out * invC) % p


def theorem_checks(G, U, dims, log, name, rowsets=None):
    """dims: dict frozenset(classes) -> d. Checks Theorems 1, 2, 3 for all K (|K| >= 2) and i in K.
    Needs relation bases: computed here from the net (direct incidence matrices)."""
    p, n, d = G.p, G.n, G.d
    R = len(U)
    INF = R
    net = Net(G, U)
    mism = 0
    pairs = 0
    sets = 0
    cvals, h1vals, maxexc = set(), set(), None
    wprime_nonzero = 0
    allK = rowsets if rowsets is not None else [K for s in range(2, R + 1) for K in itertools.combinations(range(R), s)]
    for K in allK:
        K = list(K)
        r = len(K)
        dK = dims[frozenset(K)]
        dKi = dims[frozenset(K + [INF])]
        NK = dims[("basis", frozenset(K))]
        assert NK.shape[0] == dK
        Lam = [Lambda(G, U, K, a) for a in range(d)]
        Lam1o = Lambda(G, U, K, 1 % d, degcut=True)
        Np = eC_part(G, NK, r)
        dimNp = rank(Np, p) if Np.size else 0
        ok1 = (dK == dimNp + sum(L.shape[0] for L in Lam))
        h = h1(G, NK)
        okT1 = (dKi == dK + 1 + h)
        ok2 = (dKi - dK == r + Lam1o.shape[0] - Lam[0].shape[0])
        sets += 1
        h1vals.add(h)
        if not (ok1 and okT1 and ok2):
            mism += 1
            log(f"  MISMATCH set {K}: dK={dK} dKinf={dKi} N'={dimNp} Lam={[L.shape[0] for L in Lam]} L1o={Lam1o.shape[0]} h1={h}")
        for t, i in enumerate(K):
            T = [k for k in K if k != i]
            incT = dK - dims[frozenset(T)]
            incTi = dKi - dims[frozenset(T + [INF])]
            sl = slice(t * p, (t + 1) * p)
            W = [rank(L[:, sl], p) if L.shape[0] else 0 for L in Lam]
            W1o = rank(Lam1o[:, sl], p) if Lam1o.shape[0] else 0
            wp = rank(Np[:, t * n:(t + 1) * n], p) if Np.size else 0
            wprime_nonzero += (wp > 0)
            pred_T = wp + sum(W)
            pred_Ti = wp + 1 + W1o + sum(W[1:])
            c = incTi - incT
            w = W[0]
            ok = (incT == pred_T) and (incTi == pred_Ti) and (c == 1 + W1o - w) and (0 <= c <= d) and w >= 1
            # Theorem 1, second statement
            hT = h1(G, dims[("basis", frozenset(T))])
            ok &= (c == h - hT)
            # Theorem 3(b)
            ok &= incT >= wp + w + sum(max(w + c - a, 0) for a in range(1, d))
            # Theorem 3(c)
            e = incTi - r
            if incT <= r - 1:
                ok &= e <= c - 1 <= d - 1
                if e >= 1:
                    ok &= d >= 2 and r >= 2 + sum(max(e + 2 - a, 0) for a in range(1, d))
            maxexc = e if maxexc is None else max(maxexc, e)
            cvals.add(c)
            pairs += 1
            if not ok:
                mism += 1
                log(f"  MISMATCH pair K={K} i={i}: incT={incT} pred={pred_T} incTinf={incTi} pred={pred_Ti} W={W} W1o={W1o} w'={wp} c={c} h1={h},{hT}")
    log(f"{name}: d={d}, sets {sets}, pairs {pairs}, mismatches {mism}; c values {sorted(cvals)}, h1 values {sorted(h1vals)}, "
        f"largest excess at (K+inf, row) {maxexc}, pairs with w'>0: {wprime_nonzero}")
    return mism, pairs, sets


def all_dims(net, direct=True):
    """d(S) for every non-empty set S of classes, and bases of N_K for the sets K of rows.
    direct: every d(S) from its own incidence matrix, and compared with the restriction of the
    relation space of the whole net. Otherwise only the restriction method."""
    G = net.G
    p, n = G.p, G.n
    allc = list(range(net.R + 1))
    Nfull = net.relations(allc)
    D = Nfull.shape[0]
    out = {}
    for s in range(1, net.R + 2):
        for S in itertools.combinations(allc, s):
            off = [c for c in allc if c not in S]
            cols = np.concatenate([np.arange(c * n, (c + 1) * n) for c in off]) if off else np.array([], dtype=np.int64)
            if D == 0:
                alpha = np.zeros((0, 0), dtype=np.int64)
                dS = 0
            elif off:
                alpha = nullspace(Nfull[:, cols].T % p, p)
                dS = alpha.shape[0]
            else:
                alpha = np.eye(D, dtype=np.int64)
                dS = D
            if direct:
                dd = net.relations(list(S)).shape[0]
                assert dd == dS, ("restriction and direct disagree", S, dd, dS)
            out[frozenset(S)] = dS
            if net.INF not in S:
                inc = np.concatenate([np.arange(c * n, (c + 1) * n) for c in S])
                B = (alpha @ Nfull % p)[:, inc] if dS else np.zeros((0, len(S) * n), dtype=np.int64)
                out[("basis", frozenset(S))] = B % p
    return out, D


def extend_rows_mrv(G, U, rng, node_limit=300000, tries=10):
    """Like extend_rows, with the most-constrained column chosen first (forward checking)."""
    n, M, inv = G.n, G.mult, G.inv
    Uinv = [[inv[r[x]] for x in range(n)] for r in U]
    # D[l][x][g] = u_l(x)^{-1} g
    Dl = [np.array([M[Uinv[l][x]] for x in range(n)]) for l in range(len(U))]
    for _ in range(tries):
        used = [np.zeros(n, dtype=bool) for _ in range(len(U) + 1)]
        u = [-1] * n
        nodes = [0]
        noise = rng.random((n, n))

        def feasible(x):
            ok = ~used[-1]
            for l in range(len(U)):
                ok &= ~used[l][Dl[l][x]]
            return np.flatnonzero(ok)

        def rec(t):
            if t == n:
                return True
            nodes[0] += 1
            if nodes[0] > node_limit:
                return False
            best, bx = None, None
            for x in range(n):
                if u[x] < 0:
                    f = feasible(x)
                    if best is None or len(f) < len(best):
                        best, bx = f, x
                        if len(f) == 0:
                            return False
            for g in sorted(best, key=lambda g: noise[bx, g]):
                for l in range(len(U)):
                    used[l][Dl[l][bx, g]] = True
                used[-1][g] = True
                u[bx] = int(g)
                if rec(t + 1):
                    return True
                for l in range(len(U)):
                    used[l][Dl[l][bx, g]] = False
                used[-1][g] = False
                u[bx] = -1
            return False

        if rec(0):
            return u
    return None
