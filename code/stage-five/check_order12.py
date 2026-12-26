# Order 12, p = 3: complete enumeration of the difference matrices with four rows over
# D_12 = Z_3 x| Z_2^2 (action of order 2) and over Z_3 x Z_2^2 (trivial action), normalised to
# u_1 = 1, u_2 = id (X = G), u_3(e) = u_4(e) = e (right multiplication of a row by a constant), up to the
# order of u_3, u_4. For every matrix: the 5-net K u inf, the F_3-dimensions of the relation spaces of all
# 31 sets of classes from the incidence matrix, all stages (every set of classes, every omitted class);
# and the space U of Lemma S (for D_12: Lemma S predicts dim U <= 1, as F_3 has no four distinct elements).
# For Z_3 x Z_2^2 (32256 matrices) a random sample of 3000 is tested (the trivial action is the case d = 1 of
# Theorem 6, which is [N1, Theorem 3] / CN1); D_12 is complete.
# Usage: python check_order12.py
import sys, itertools, time
import numpy as np
import s5lib as S

p = 3


def orthomorphisms(G):
    n = G.n
    out = []
    sig = [-1] * n
    used = [False] * n
    usedd = [False] * n
    sig[0] = 0
    used[0] = usedd[0] = True

    def rec(x):
        if x == n:
            out.append(list(sig))
            return
        for g in range(n):
            if used[g]:
                continue
            d = int(G.mul[G.inv[x], g])
            if usedd[d]:
                continue
            sig[x] = g
            used[g] = usedd[d] = True
            rec(x + 1)
            used[g] = usedd[d] = False
        sig[x] = -1
    rec(1)
    return np.array(out, dtype=np.int64)


def all_dims(G, rows):
    L = S.incidence(G, rows)
    S.net_axioms(G, L, len(rows) + 1)
    k = len(rows) + 1
    d = {}
    for mask in range(1, 1 << k):
        cl = [c for c in range(k) if mask >> c & 1]
        d[mask] = S.dim_rel(G, L, cl, p)
    return d, k


t0 = time.time()
for name, sbit in (('D_12 = Z_3 x| Z_2^2', 1), ('Z_3 x Z_2^2', None)):
    G = S.Group(p, 2, sbit)
    n = G.n
    O = orthomorphisms(G)
    # pairs sigma < rho with x -> sigma(x)^{-1} rho(x) a bijection
    pairs = []
    for a in range(len(O)):
        D = G.mul[G.inv[O[a]][None, :], O[a + 1:]]          # (m, n)
        srt = np.sort(D, axis=1)
        ok = (srt == np.arange(n)[None, :]).all(axis=1)
        for b in np.nonzero(ok)[0]:
            pairs.append((a, a + 1 + int(b)))
    print('%s: %d normalised orthomorphisms, %d difference matrices with four rows (unordered u_3, u_4)  (%.0fs)'
          % (name, len(O), len(pairs), time.time() - t0), flush=True)
    if sbit is None:
        import random
        pairs = random.Random(12).sample(pairs, 3000)
        print('   random sample of %d of them' % len(pairs))
    viol = {}
    dimUs = {}
    w2 = 0
    inc5 = {}
    dKinf = {}
    for (a, b) in pairs:
        rows = [np.zeros(n, dtype=np.int64), np.arange(n), O[a], O[b]]
        assert S.is_difference_matrix(G, rows)
        if sbit is not None:
            dimU, has_w2, crit, indep = S.criterion(G, rows, p)
            assert indep and not any(crit)
            dimUs[dimU] = dimUs.get(dimU, 0) + 1
            w2 += has_w2
        d, k = all_dims(G, rows)
        full = (1 << k) - 1
        dKinf[d[full]] = dKinf.get(d[full], 0) + 1
        for mask in range(1, 1 << k):
            size = bin(mask).count('1')
            if size < 2:
                continue
            for c in range(k):
                if mask >> c & 1:
                    inc = d[mask] - d[mask ^ (1 << c)]
                    if mask == full and c != k - 1:
                        inc5[inc] = inc5.get(inc, 0) + 1
                    if inc > size - 1:
                        key = (size, 'inf' if c == k - 1 else 'row')
                        viol[key] = viol.get(key, 0) + 1
    print('   d(K u inf) values: %s; increments of stage 5 for a row: %s (allowed 4)' % (dKinf, inc5))
    if sbit is not None:
        print('   dim U values: %s; matrices whose U contains a vector of weight 2: %d (Lemma S: 0)' % (dimUs, w2))
    print('   violated stages (number of classes, omitted class): %s' % (viol if viol else 'none'))
    print('   (%.0fs)' % (time.time() - t0), flush=True)
