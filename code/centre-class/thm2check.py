"""Independent check of Theorems 1, 2, 3 of the note on small nets.
For every set K of >= 2 rows and every row i in K:
  * the increments inc_T(i), inc_{T+inf}(i) and d(K+inf) - d(K) are read off ranks of incidence matrices;
  * the right-hand sides of Theorem 2 are computed from the relation space N_K (kernel of the incidence
    matrix), decomposed with the projections E_a f(g) = |H|^-1 sum_h theta(h)^-a f(hg);
  * dim H^1(G, N_K) is computed as the H-invariants of H^1(P, N_K) = ker(Norm)/(tau - 1)N_K (Theorem 1);
  * Theorem 3: 0 <= c <= d, and the excess bound when the rows-only stage holds."""
import itertools, random, sys, time
import numpy as np
from gf import rref, rank, nullspace, intersect_coord_zero
from netlib import SemiDirect, Net, check_difference_matrix

out = open(sys.argv[1] if len(sys.argv) > 1 else "thm2check.out", "w", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); out.write(s + "\n"); out.flush()


def theta_order(G):
    p = G.p
    o = 1
    for v in G.th:
        k = 1
        while pow(v, k, p) != 1:
            k += 1
        o = max(o, k) if o % k == 0 or k % o == 0 else o * k
    return o


def random_dm(G, nrows, seed, attempts=300, budget=4000):
    """Rows u_0 = 1, u_1 = id (X = G), further rows by randomized backtracking
    (most constrained column first); restart from scratch on failure."""
    n = G.n
    rng = random.Random(seed)
    Q = G.mul[G.inv]          # Q[a, g] = a^-1 g
    for _ in range(attempts):
        rows = [np.full(n, G.e, dtype=np.int64), np.arange(n, dtype=np.int64)]
        ok = True
        while ok and len(rows) < nrows:
            used = [set() for _ in rows]
            u = [-1] * n
            cnt = [budget]
            def cands(x):
                return [g for g in range(n) if all(int(Q[rows[l][x], g]) not in used[l] for l in range(len(rows)))]
            def dfs(left):
                if not left:
                    return True
                cnt[0] -= 1
                if cnt[0] < 0:
                    return False
                best, bc = None, None
                for x in left:
                    c = cands(x)
                    if best is None or len(c) < len(bc):
                        best, bc = x, c
                        if len(c) <= 1:
                            break
                rng.shuffle(bc)
                rest = [y for y in left if y != best]
                for g in bc:
                    qs = [int(Q[rows[l][best], g]) for l in range(len(rows))]
                    for l in range(len(rows)): used[l].add(qs[l])
                    u[best] = g
                    if dfs(rest):
                        return True
                    for l in range(len(rows)): used[l].discard(qs[l])
                return False
            if dfs(list(range(n))):
                rows.append(np.array(u, dtype=np.int64))
            else:
                ok = False
        if ok:
            return rows
    return None


def family_rows(G, ring_mul, mus, lams, ks, theta):
    """u_i(j, w) = (mu_i j) tau^{theta(mu_i j)(lam_i w + k_i(j))}, X = H x F_p (same encoding as G)."""
    p = G.p
    rows = []
    for i, mu in enumerate(mus):
        u = np.zeros(G.n, dtype=np.int64)
        for j in G.H:
            e = ring_mul(mu, j)
            for w in range(p):
                u[G.hidx[j] * p + w] = G.elem(e, theta(e) * (lams[i] * w + ks[i][j]))
        rows.append(u)
    return rows


def analyse(name, G, rows, max_rows_sets=None):
    t0 = time.time()
    p, n, r = G.p, G.n, len(rows)
    assert n % p == 0 and n % (p * p) != 0
    d = theta_order(G)
    assert check_difference_matrix(G, rows), "not a difference matrix"
    net = Net(G, rows)
    assert net.check(), "not a net"
    INF = r
    # dims of relation spaces of all sets of classes
    B, piv = rref(net.incidence(list(range(r + 1))), p)
    dimN = {(): 0}
    for k in range(1, r + 2):
        for S in itertools.combinations(range(r + 1), k):
            cols = [c * n + s for c in S for s in range(n)]
            dimN[S] = n * k - rank(B[:, cols], p)
    # relation space of all rows (kernel of the rows-only incidence matrix)
    Nall = nullspace(net.incidence(list(range(r))), p)
    A = net.incidence(list(range(r)))
    assert not ((A @ Nall.T) % p).any()
    assert Nall.shape[0] == dimN[tuple(range(r))]
    Hel = [G.hidx[h] * p for h in G.H]               # the elements (h, 0)
    invH = pow(len(G.H), p - 2, p)
    tau_pows = [G.elem(G.H[0], z) for z in range(p)]  # tau^z (G.H[0] is the zero of H)

    def E(a, F):
        """apply E_a componentwise to rows F (m x (blocks*n))."""
        F = np.asarray(F, dtype=np.int64)
        m, L = F.shape
        nb = L // n
        Fr = F.reshape(m, nb, n)
        res = np.zeros_like(Fr)
        for k, hg in enumerate(Hel):
            c = pow(G.th[k], (-a) % (p - 1), p)
            res = (res + c * Fr[:, :, G.mul[hg]]) % p
        return (res * invH % p).reshape(m, L)

    def rho(g, F):
        F = np.asarray(F, dtype=np.int64)
        m, L = F.shape
        nb = L // n
        return F.reshape(m, nb, n)[:, :, G.mul[G.inv[g]]].reshape(m, L)

    def dim(F):
        return 0 if len(F) == 0 else rank(F, p)

    def h1(NK):
        if NK.shape[0] == 0:
            return 0
        tau = tau_pows[1]
        Norm = np.zeros_like(NK)
        X = NK.copy()
        for z in range(p):
            Norm = (Norm + X) % p
            X = rho(tau, X)
        # V = ker(Norm) on N: coefficient vectors a with a*Norm = 0
        C = nullspace(Norm.T, p)
        V = (C @ NK) % p if C.shape[0] else np.zeros((0, NK.shape[1]), dtype=np.int64)
        U = (rho(tau, NK) - NK) % p
        # Q = |H|^-1 sum_h rho(h) S_{theta(h)}
        QV = np.zeros_like(V)
        for k, hg in enumerate(Hel):
            S = np.zeros_like(V); X = V.copy()
            for j in range(G.th[k]):
                S = (S + X) % p; X = rho(tau, X)
            QV = (QV + rho(hg, S)) % p
        QV = QV * invH % p
        dU = dim(U)
        return dim(np.vstack([QV, U])) - dU

    nchk = 0
    bad = []
    stats = {"stage_fail": 0, "max_excess": -99, "c_values": set(), "w1_nonzero": 0, "h1_values": set()}
    Ks = [K for k in range(2, r + 1) for K in itertools.combinations(range(r), k)]
    for K in Ks:
        rK = len(K)
        outside = [l * n + s for l in range(r) if l not in K for s in range(n)]
        NKfull = intersect_coord_zero(Nall, outside, p)
        cols = [l * n + s for l in K for s in range(n)]
        NK = NKfull[:, cols] if NKfull.shape[0] else np.zeros((0, rK * n), dtype=np.int64)
        assert NK.shape[0] == dimN[K]
        # Theorem 1
        h = h1(NK)
        stats["h1_values"].add(h)
        lhs1 = dimN[K + (INF,)] - dimN[K]
        if lhs1 != 1 + h:
            bad.append(("Thm1", K, lhs1, h))
        # Lambda_a(K), Lambda_1^o(K)
        Lam = [E(a, NK) if NK.shape[0] else NK for a in range(d)]
        a1 = 1 % d
        L1 = Lam[a1]
        # degree <= p-2 in every component  <=>  sum_z f_l(tau^z) = 0 for all l
        sumcols = [[t * n + tz for tz in tau_pows] for t in range(rK)]
        if L1.shape[0]:
            S = np.stack([L1[:, sc].sum(axis=1) % p for sc in sumcols], axis=1)
            Cc = nullspace(S.T, p)
            L1o = (Cc @ L1) % p if Cc.shape[0] else np.zeros((0, L1.shape[1]), dtype=np.int64)
        else:
            L1o = L1
        lhs2 = dimN[K + (INF,)] - dimN[K]
        rhs2 = rK + dim(L1o) - dim(Lam[0])
        if lhs2 != rhs2:
            bad.append(("Thm2(2)", K, lhs2, rhs2))
        for t, i in enumerate(K):
            T = tuple(x for x in K if x != i)
            blk = slice(t * n, (t + 1) * n)
            W = NK[:, blk]
            Wa = [dim(E(a, W)) if W.shape[0] else 0 for a in range(d)]
            eC = sum(E(a, W) for a in range(d)) % p if W.shape[0] else W
            wp = dim((W - eC) % p) if W.shape[0] else 0
            if wp: stats["w1_nonzero"] += 1
            W1o = dim(L1o[:, blk]) if L1o.shape[0] else 0
            incT = dimN[K] - dimN[T]
            incTi = dimN[K + (INF,)] - dimN[T + (INF,)]
            f1 = wp + sum(Wa)
            f2 = wp + 1 + W1o + sum(Wa[a] for a in range(1, d)) if d > 1 else wp + 1 + W1o
            nchk += 1
            if (incT, incTi) != (f1, f2):
                bad.append(("Thm2(3)", K, i, (incT, incTi), (f1, f2)))
            crit = (f2 <= rK)
            if crit != (incTi <= rK):
                bad.append(("criterion", K, i))
            c = incTi - incT
            stats["c_values"].add(c)
            if not (0 <= c <= d) or c != 1 + W1o - Wa[0]:
                bad.append(("Thm3(a)", K, i, c, W1o, Wa[0]))
            e = incTi - rK
            stats["max_excess"] = max(stats["max_excess"], e)
            if e > 0:
                stats["stage_fail"] += 1
            if incT <= rK - 1:
                if e > c - 1:
                    bad.append(("Thm3(c) e<=c-1", K, i))
                if e >= 1:
                    need = 2 + sum(max(e + 2 - a, 0) for a in range(1, d))
                    if rK < need:
                        bad.append(("Thm3(c) r bound", K, i, rK, need))
    say("%-44s n=%3d p=%2d d=%d r=%d  dim N(all)=%d | pairs (K,i) checked %d, mismatches %d | stage failures (K+inf, row) %d, max excess %d, c values %s, pairs with w'>0: %d, H^1 dims %s  (%.1fs)"
        % (name, n, p, d, r, dimN[tuple(range(r + 1))], nchk, len(bad), stats["stage_fail"], stats["max_excess"],
           sorted(stats["c_values"]), stats["w1_nonzero"], sorted(stats["h1_values"]), time.time() - t0))
    for b in bad[:20]:
        say("   MISMATCH", b)
    return bad


def f4mul(x, y):
    # F_4 = F_2[w]/(w^2+w+1), (a, b) = a + b w
    a, b = x; c, d = y
    return ((a * c + b * d) % 2, (a * d + b * c + b * d) % 2)


def run_all(which):
    allbad = []
    if "ce" in which:
        for p in (5, 7):
            th = lambda h: (-1) ** h[0]
            G = SemiDirect(p, [2, 2], th)
            mus = [(0, 0), (1, 0), (0, 1), (1, 1)]
            lams = [0, 1, 2, 3]
            eps4 = {j: th(f4mul(mus[3], j)) % p for j in G.H}
            ks = [{j: 0 for j in G.H}, eps4, {j: 0 for j in G.H}, {j: 0 for j in G.H}]
            rows = family_rows(G, f4mul, mus, lams, ks, th)
            allbad += analyse("[CE] family Z_%d x| F_4, k_2 = eps_4" % p, G, rows)
    if "d3" in which:
        for p in (7, 13):
            th = lambda h: pow(2 if p == 7 else 3, h[0], p)     # order 3
            G = SemiDirect(p, [3], th)
            mul3 = lambda x, y: ((x[0] * y[0]) % 3,)
            rng = random.Random(p)
            for trial in range(3):
                mus = [(0,), (1,), (2,)]
                lams = rng.sample(range(p), 3)
                ks = [{j: rng.randrange(p) for j in G.H} for _ in range(3)]
                rows = family_rows(G, mul3, mus, lams, ks, th)
                allbad += analyse("family Z_%d x| F_3 (d=3), random k #%d" % (p, trial), G, rows)
    if "rand" in which:
        cases = [("D_12 = Z_3 x| Z_2^2 (C = Z_2)", 3, [2, 2], lambda h: (-1) ** h[0], 4),
                 ("Z_7 x| Z_3 (d=3)", 7, [3], lambda h: pow(2, h[0], 7), 3),
                 ("Z_3 x Z_2^2 (d=1)", 3, [2, 2], lambda h: 1, 4),
                 ("Z_5 x Z_2^2 (d=1)", 5, [2, 2], lambda h: 1, 4),
                 ("Z_5 x| Z_2^2 dihedral (d=2)", 5, [2, 2], lambda h: (-1) ** h[0], 4),
                 ("Z_7 x| Z_3^2 (d=3, C = Z_3)", 7, [3, 3], lambda h: pow(2, h[0], 7), 3)]
        for name, p, mods, th, nr in cases:
            G = SemiDirect(p, mods, th)
            for seed in range(2):
                rows = random_dm(G, nr, seed * 101 + p)
                if rows is None:
                    say(name, "no rows found"); continue
                allbad += analyse(name + " random DM seed %d" % seed, G, rows)
    if "o63" in which:
        p = 7
        def f9mul(x, y):
            a, b = x; c, d = y
            return ((a * c - b * d) % 3, (a * d + b * c) % 3)
        th = lambda h: pow(2, h[0], 7)
        G = SemiDirect(p, [3, 3], th)
        mus = [(1, 0), (0, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2)]
        lams = list(range(7)); t = [0, 0, 0, 0, 1, 1, 2]
        ks = [{j: (t[i] * pow(th(j), p - 2, p)) % p for j in G.H} for i in range(7)]
        rows = family_rows(G, f9mul, mus, lams, ks, th)
        allbad += analyse("order 63 net of Theorem 4 (all 7 rows)", G, rows)
    say("TOTAL mismatches:", len(allbad))


if __name__ == "__main__":
    run_all(sys.argv[2:] if len(sys.argv) > 2 else ["ce", "d3", "rand", "o63"])
