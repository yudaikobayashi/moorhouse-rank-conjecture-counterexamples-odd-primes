"""Independent check of the 5-net of order n = 4p over the dihedral group of order 4p.
Usage: python check_net.py [howard_myrvold.html] p1 p2 ...
The group is realised as pairs (e, A): e in {0,1} (the central involution c) and A an affine
map z -> s*z + t of Z_p (s = +1 or -1), multiplied by composition. Nothing is imported from
the program under test. Needs numpy."""
import itertools, re, sys, time
import numpy as np

def rank_mod(M, p):
    """Gauss elimination over F_p."""
    M = np.array(M, dtype=np.int64) % p
    r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        q = r + nz[0]
        if q != r: M[[r, q]] = M[[q, r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        rows = np.nonzero(M[:, c])[0]; rows = rows[rows > r]
        M[rows] = (M[rows] - np.outer(M[rows, c], M[r])) % p
        r += 1
        if r == M.shape[0]: break
    return r

def rank_sparse(rows, p):
    """Second routine: pure Python, rows as dictionaries, no numpy."""
    piv = {}
    for row in rows:
        v = {j: x % p for j, x in row.items() if x % p}
        while v:
            j = min(v)
            if j not in piv:
                inv = pow(v[j], -1, p); piv[j] = {k: x * inv % p for k, x in v.items()}; break
            a = v[j]
            for k, x in piv[j].items():
                y = (v.get(k, 0) - a * x) % p
                if y: v[k] = y
                else: v.pop(k, None)
    return len(piv)

def group(p):
    els = [(e, s, t) for e in (0, 1) for s in (1, p - 1) for t in range(p)]
    mul = lambda g, h: (g[0] ^ h[0], g[1] * h[1] % p, (g[1] * h[2] + g[2]) % p)
    return els, mul, (0, 1, 0)

def build(p):
    els, mul, one = group(p); n = 4 * p
    inv = {g: next(h for h in els if mul(g, h) == one) for g in els}
    tau, c, s = (0, 1, 1), (1, 1, 0), (0, p - 1, 0)
    assert mul(mul(s, tau), s) == inv[tau] and all(mul(c, g) == mul(g, c) for g in els)
    def power(g, k):
        r = one
        for _ in range(k): r = mul(r, g)
        return r
    a = [(0, 0), (1, 0), (0, 1), (1, 1)]; g = [(0, 0), (1, 1), (1, 0), (0, 1)]
    dot = lambda x, y: (x[0] * y[0] + x[1] * y[1]) % 2
    X = [(j, w) for j in itertools.product((0, 1), repeat=2) for w in range(p)]
    u = []
    for i in range(4):
        row = []
        for j, w in X:
            beta = i * w + ((-1) ** (j[0] + j[1]) if i == 1 else 0)
            b = (-1) ** dot(a[i], j) * beta % p
            row.append(mul(mul(power(c, dot(g[i], j)), power(s, dot(a[i], j))), power(tau, b)))
        u.append(row)
    for i, l in itertools.permutations(range(4), 2):         # difference matrix
        assert len({mul(inv[u[l][x]], u[i][x]) for x in range(n)}) == n
    idx = {h: k for k, h in enumerate(els)}
    lab = np.array([[x] + [idx[mul(y, u[i][x])] for i in range(4)] for x in range(n) for y in els])
    # fibre of the quotient AG(2,4): (j, class of y modulo <tau>)
    fib = [(X[x][0], y[0], y[1]) for x in range(n) for y in els]
    return n, lab, fib

def is_net(n, lab):
    N, k = lab.shape
    return N == n * n and all((np.bincount(lab[:, i], minlength=n) == n).all() for i in range(k)) and \
        all(len(set(zip(lab[:, i].tolist(), lab[:, l].tolist()))) == n * n for i, l in itertools.combinations(range(k), 2))

def inc(n, lab, S):
    A = np.zeros((lab.shape[0], n * len(S)), dtype=np.int64)
    for q, i in enumerate(S): A[np.arange(lab.shape[0]), q * n + lab[:, i]] = 1
    return A

def report(name, n, lab, p, second=False):
    k = lab.shape[1]; assert is_net(n, lab)
    print(f"{name}: order {n}, p = {p}, {k}-net verified from the definition")
    full = inc(n, lab, range(k)); R = rank_mod(full, p)
    one = np.ones((full.shape[0], 1), dtype=np.int64)
    print(f"  rank {R} = {k}n - {k*n-R}; lines x points {rank_mod(full.T, p)}; with all-one word added {rank_mod(np.hstack([full, one]), p)}")
    for r in range(3, k):
        for S in itertools.combinations(range(k), r):
            Q = rank_mod(inc(n, lab, S), p)
            t = f"  classes {S}: rank {Q} = {r}n - {r*n-Q}"
            if r == k - 1:
                t += f"; difference {R-Q}, conjectured >= {n-k+1}: {'VIOLATED' if R-Q < n-k+1 else 'ok'}"
                A = inc(n, lab, S)
                assert rank_mod(A.T, p) == Q == rank_mod(np.hstack([A, one]), p)
            print(t)
    if second:
        def rows(S): return [{q * n + int(L[i]): 1 for q, i in enumerate(S)} for L in lab]
        print("  second rank routine:", rank_sparse(rows(range(k)), p), [rank_sparse(rows(S), p) for S in itertools.combinations(range(k), k - 1)])

def no_transversal(p, n, lab, fib):
    """For each of the 16 fibres Q: the net lines whose image passes through Q are 5p in number
    and cover each point of Q 5 times and every other point once. So a transversal T has
    5p = |T| + 4|T n Q| = 4p + 4|T n Q|, impossible for odd p."""
    fib = np.array([hash(f) for f in fib]); Fs = sorted(set(fib.tolist())); assert len(Fs) == 16
    for f in Fs:
        inQ = fib == f; cover = np.zeros(len(fib), dtype=int); m = 0
        for i in range(5):
            L = np.unique(lab[inQ, i]); m += len(L); cover += np.isin(lab[:, i], L)
        assert m == 5 * p and (cover[inQ] == 5).all() and (cover[~inQ] == 1).all()
    print(f"  no transversal: covering identity verified for all 16 fibres (5p = 4p + 4t has no solution)")

if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0].endswith(".html"):                   # control: Howard-Myrvold, p = 2
        pairs = re.findall(r"(?<!\d)(\d)(\d)(?!\d)", re.sub(r"<[^>]*>", "", open(args.pop(0), encoding="latin-1").read()))[-100:]
        lab = np.array([[r // 10, r % 10, int(a), int(b)] for r, (a, b) in enumerate(pairs)])
        report("Howard-Myrvold", 10, lab, 2, True)
    # control: 5 classes of AG(2,7), equality in the conjecture
    report("AG(2,7), 5 classes", 7, np.array([[x, y, (x + y) % 7, (x + 2 * y) % 7, (x + 3 * y) % 7] for x in range(7) for y in range(7)]), 7, True)
    for p in map(int, args):
        t = time.time(); n, lab, fib = build(p)
        report(f"dihedral net, p = {p}", n, lab, p, p <= 7)
        no_transversal(p, n, lab, fib)
        print(f"  {time.time()-t:.1f} s", flush=True)
