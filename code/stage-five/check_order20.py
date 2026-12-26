# Order 20 = 4*5, G = Z_5 x| Z_2^2 (the dihedral group of order 20, i.e. Z_2 x D_10), p = 5, d = 2.
# Builds difference matrices with four rows in three ways and compares, for every row i,
#   prediction: condition (b) of Theorem 5 with t_i != 0, computed by linear algebra from the rows
#   (space U of leading vectors of relations of degree <= 1, Lemma S, the constant c'_i), with
#   fact: stage 5 of (K u inf, i) on the F_5-rank of the incidence matrix.
# Sources: (1) the family of [CE, 6.1] with q = 4 and random k_l (all k_l lie in the span of the signs);
#          (2) SAT: u_1 = 1, u_2 = id, u_3, u_4 arbitrary, with condition (b) imposed column by column for
#              random distinct lambda_l and random constants a_lm (the solver chooses f, g and the H-parts freely);
#          (3) SAT without any extra condition (random phases).
# Usage: python check_order20.py [n_b] [n_free] [seconds]
import sys, random, itertools, threading, time
import numpy as np
from pysat.solvers import Glucose4
from pysat.card import CardEnc, EncType
import s5lib as S

p = 5
G = S.Group(p, 2, sbit=1)
n = G.n
rng = random.Random(20261227)


def family_rows(lam, k):
    """[CE, 6.1], q = 4: V = F_2^2, X = V x F. a_i, g_i as in [CE, 1]."""
    a = [(0, 0), (1, 0), (0, 1), (1, 1)]
    g = [(0, 0), (1, 1), (1, 0), (0, 1)]
    V = [(0, 0), (1, 0), (0, 1), (1, 1)]
    rows = []
    for i in range(4):
        row = []
        for jv, j in enumerate(V):
            for w in range(p):
                cbit = (g[i][0] * j[0] + g[i][1] * j[1]) % 2
                sbit = (a[i][0] * j[0] + a[i][1] * j[1]) % 2
                e = -1 if sbit else 1
                beta = (lam[i] * w + k[i][jv]) % p
                row.append((cbit | (sbit << 1)) * p + (e * beta) % p)
        rows.append(np.array(row))
    return rows


def sat_rows(lam=None, A=None, seconds=10.0, seed=0, rel=None):
    """u_1 = e, u_2 = x (X = G), u_3 = sigma, u_4 = rho. Optional condition (b): the points
    (lambda_l, beta_l - sum_m A[l][m] eps_m) are collinear in every column."""
    sv = lambda x, g: 1 + x * n + g
    rv = lambda x, g: 1 + n * n + x * n + g
    yv = lambda x, g: 1 + 2 * n * n + x * n + g
    top = 3 * n * n
    cls = []

    def exactly_one(lits):
        nonlocal top
        cnf = CardEnc.equals(lits=lits, bound=1, top_id=top, encoding=EncType.seqcounter)
        top = max(top, cnf.nv)
        cls.extend(cnf.clauses)
    for v in (sv, rv):
        for x in range(n):
            exactly_one([v(x, g) for g in range(n)])
        for g in range(n):
            exactly_one([v(x, g) for x in range(n)])
            exactly_one([v(x, int(G.mul[x, g])) for x in range(n)])      # x^{-1} u(x) = g
    for g in range(n):
        exactly_one([yv(x, g) for x in range(n)])
    for x in range(n):
        for a_ in range(n):
            for b_ in range(n):
                cls.append([-sv(x, a_), -rv(x, b_), yv(x, int(G.mul[G.inv[a_], b_]))])
    nforb = 0
    if lam is not None:
        def ybar(l, vals):
            eps = [G.eps(v) for v in vals]
            beta = (eps[l] * G.zpart(vals[l])) % p
            return (beta - sum(A[l][m] * eps[m] for m in range(4))) % p
        for x in range(n):
            for a_ in range(n):
                for b_ in range(n):
                    vals = [0, x, a_, b_]
                    y = [ybar(l, vals) for l in range(4)]
                    ok = all(((y[l] - y[0]) * (lam[1] - lam[0]) - (y[1] - y[0]) * (lam[l] - lam[0])) % p == 0 for l in (2, 3))
                    if not ok:
                        cls.append([-sv(x, a_), -rv(x, b_)])
                        nforb += 1
    if rel is not None:
        # one relation of degree <= 1: sum_l c_l beta_l + sum_m c'_m eps_m = 0 in every column
        c, cp = rel
        for x in range(n):
            for a_ in range(n):
                for b_ in range(n):
                    vals = [0, x, a_, b_]
                    eps = [G.eps(v) for v in vals]
                    tot = sum(c[l] * eps[l] * G.zpart(vals[l]) + cp[l] * eps[l] for l in range(4))
                    if tot % p:
                        cls.append([-sv(x, a_), -rv(x, b_)])
    s = Glucose4(bootstrap_with=cls)
    r2 = random.Random(seed)
    s.set_phases([v if r2.random() < 0.5 else -v for v in range(1, 2 * n * n + 1)])
    timer = threading.Timer(seconds, lambda: s.interrupt())
    timer.start()
    res = s.solve_limited(expect_interrupt=True)
    timer.cancel()
    rows = None
    if res:
        m = set(l for l in s.get_model() if l > 0)
        sig = [next(g for g in range(n) if sv(x, g) in m) for x in range(n)]
        rho = [next(g for g in range(n) if rv(x, g) in m) for x in range(n)]
        rows = [np.zeros(n, dtype=np.int64), np.arange(n), np.array(sig), np.array(rho)]
    s.delete()
    return res, rows


stats = {}


def record(source, rows):
    assert S.is_difference_matrix(G, rows)
    dimU, w2, crit, indep = S.criterion(G, rows, p)
    assert indep
    dKi, dTi, dK, dT = S.stage_data(G, rows, p)
    out = []
    for i in range(4):
        inc5 = dKi - dTi[i]
        inc4 = dK - dT[i]
        fails = inc5 > 4
        key = (source, 'stage4 ok' if inc4 <= 3 else 'stage4 FAILS', 'crit' if crit[i] else 'no crit', 'fails' if fails else 'holds', inc5)
        stats[key] = stats.get(key, 0) + 1
        out.append(inc5)
    inf_inc = dKi - dK
    stats[(source, 'Lemma S violated' if w2 else 'Lemma S ok', 'dimU=%d' % dimU, 'inf increment %d' % inf_inc)] = \
        stats.get((source, 'Lemma S violated' if w2 else 'Lemma S ok', 'dimU=%d' % dimU, 'inf increment %d' % inf_inc), 0) + 1
    return out


t0 = time.time()
nb = int(sys.argv[1]) if len(sys.argv) > 1 else 30
nfree = int(sys.argv[2]) if len(sys.argv) > 2 else 10
sec = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0

# (1) family
for trial in range(12):
    lam = rng.sample(range(p), 4)
    k = [[rng.randrange(p) if rng.random() < 0.6 else 0 for _ in range(4)] for _ in range(4)]
    record('family', family_rows(lam, k))
fam_fail = sum(v for kk, v in stats.items() if kk[0] == 'family' and len(kk) == 5 and kk[3] == 'fails')
print('family done (%.0fs)' % (time.time() - t0), flush=True)

# (2) SAT with condition (b)
nsat = nunsat = nund = 0
for trial in range(nb):
    lam = rng.sample(range(p), 4)
    A = [[rng.randrange(p) for _ in range(4)] for _ in range(4)]
    res, rows = sat_rows(lam, A, sec, seed=trial)
    if res:
        nsat += 1
        record('SAT with (b)', rows)
    elif res is False:
        nunsat += 1
    else:
        nund += 1
print('SAT with (b): %d instances, solutions %d, no solution %d, undecided %d (%.0fs)' % (nb, nsat, nunsat, nund, time.time() - t0), flush=True)

# (3) SAT without condition
for trial in range(nfree):
    res, rows = sat_rows(None, None, sec, seed=1000 + trial)
    if res:
        record('SAT free', rows)
print('SAT free: %d instances (%.0fs)' % (nfree, time.time() - t0), flush=True)

# (4) SAT with one prescribed relation of degree <= 1 (leading vector c of weight 2, 3 or 4)
by_w = {}
for trial in range(nb):
    w = [2, 3, 4][trial % 3]
    while True:
        c = [0] * 4
        for l in rng.sample(range(4), w - 1):
            c[l] = rng.randrange(1, p)
        rest = [l for l in range(4) if c[l] == 0]
        c[rest[0]] = (-sum(c)) % p
        if sum(1 for v in c if v) == w:
            break
    cp = [rng.randrange(p) for _ in range(4)]
    res, rows = sat_rows(None, None, sec, seed=2000 + trial, rel=(c, cp))
    key = 'weight %d' % w
    by_w.setdefault(key, {'SAT': 0, 'UNSAT': 0, 'undecided': 0})
    by_w[key]['SAT' if res else ('UNSAT' if res is False else 'undecided')] += 1
    if res:
        record('SAT one rel', rows)
print('SAT with one relation of degree <= 1, by weight of its leading vector:', by_w, '(%.0fs)' % (time.time() - t0), flush=True)
print('   Lemma S predicts no solution for weight 2.')
bad_w2 = by_w.get('weight 2', {}).get('SAT', 0)

print()
print('per (net, row): source | 4-net stage | condition (b) with t_i != 0 | stage 5 on the incidence matrix | increment : count')
for kk in sorted(k for k in stats if len(k) == 5):
    print('  %-13s | %-12s | %-7s | %-5s | %d : %d' % (kk + (stats[kk],)))
print('per net: source | Lemma S | dim U | increment for inf (allowed 4) : count')
for kk in sorted(k for k in stats if len(k) == 4):
    print('  %-13s | %s | %s | %s : %d' % (kk + (stats[kk],)))
bad = [kk for kk in stats if len(kk) == 5 and kk[1] == 'stage4 ok' and ((kk[2] == 'crit') != (kk[3] == 'fails'))]
bad += [kk for kk in stats if len(kk) == 5 and kk[2] == 'crit' and kk[3] != 'fails']
bad += [kk for kk in stats if len(kk) == 5 and kk[3] == 'fails' and kk[4] != 5]
bad += [kk for kk in stats if len(kk) == 4 and (kk[1] != 'Lemma S ok' or int(kk[3].split()[-1]) > 4)]
if bad_w2:
    bad.append('a solution with a relation of weight 2')
print('MISMATCHES with Lemma S / Theorem 5:', bad if bad else 'none')
print('total %.0fs' % (time.time() - t0))
