"""Independent check of p-ranks of all class subsets in some known large nets.

usage: python check_known_nets.py [name ...]      (no name: all)
Data: ../recheck_maximal_f/data/sage_database.py  (SageMath, combinat/designs/database.py),
or the path in the environment variable SAGE_DATABASE.  The file is read as text, never executed.
Every subset of classes is ranked directly from its own incidence matrix.
"""
import ast, os, re, sys, time
from itertools import combinations, product
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DB = os.environ.get("SAGE_DATABASE",
     os.path.join(HERE, "..", "recheck_maximal_f", "data", "sage_database.py"))
SRC = open(DB, encoding="utf-8").read()

# ---------- reading the data (text only) ----------
def body(name):
    a = SRC.index("def %s(" % name)
    b = SRC.find("\ndef ", a + 5)
    s = SRC[a:b if b > 0 else None]
    return s.split('"""', 2)[2]          # drop the docstring

class Sub(ast.NodeTransformer):          # evaluates z, z+1 for z = 2
    def visit_Name(self, node):
        assert node.id == "z"
        return ast.Constant(2)
    def visit_BinOp(self, node):
        self.generic_visit(node)
        assert isinstance(node.op, ast.Add)
        return ast.Constant(node.left.value + node.right.value)

def lit(name, var):
    m = re.search(r"^    %s = (?=[\[(])" % var, body(name), re.M)
    s = body(name)[m.end():]
    d = 0
    for i, ch in enumerate(s):
        d += (ch in "[(") - (ch in "])")
        if d == 0:
            break
    s = s[:i + 1]
    if var == "M" and re.search(r"\]\s*$", s) and s.count("[0]*35"):
        s = s.replace("[0]*35", repr([0] * 35))
    t = Sub().visit(ast.parse(re.sub(r"\s*\n\s*", " ", s), mode="eval"))
    return ast.literal_eval(t)

def squares(name, k):
    w = re.search(r'M = """(.*?)"""', SRC[SRC.index("def %s(" % name):], re.S).group(1).split()
    n = len(w) // k
    return n, [[[ord(c) - 97 for c in w[r * k + s]] for r in range(n)] for s in range(k)]

# ---------- nets: list of label arrays (one per class) on the n^2 points ----------
def verify_net(n, cl):
    for c in cl:
        assert len(c) == n * n
        assert np.array_equal(np.bincount(c, minlength=n), np.full(n, n))
    for a, b in combinations(cl, 2):
        assert len(np.unique(a * n + b)) == n * n
    return True

def net_from_squares(n, L):
    for S in L:                          # Latin
        for r in range(n):
            assert sorted(S[r]) == list(range(n))
            assert sorted(S[i][r] for i in range(n)) == list(range(n))
    for S, T in combinations(L, 2):      # orthogonal
        assert len({(S[r][c], T[r][c]) for r in range(n) for c in range(n)}) == n * n
    R, C = np.divmod(np.arange(n * n), n)
    return [R, C] + [np.array(S).reshape(-1) for S in L]

def net_from_dm(mods, rows):
    """points (x, g); class oo: x; class i: g + rows[x][i]"""
    G = list(product(*map(range, mods)))
    idx = {g: i for i, g in enumerate(G)}
    n = len(G)
    tup = lambda v: tuple(v) if isinstance(v, (tuple, list)) else (v,)
    rows = [[tuple(a % m for a, m in zip(tup(v), mods)) if v != 0 or len(mods) == 1
             else (0,) * len(mods) for v in r] for r in rows]
    assert len(rows) == n
    k = len(rows[0])
    add = lambda a, b: tuple((x + y) % m for x, y, m in zip(a, b, mods))
    sub = lambda a, b: tuple((x - y) % m for x, y, m in zip(a, b, mods))
    for i, j in combinations(range(k), 2):       # difference matrix
        assert len({sub(r[i], r[j]) for r in rows}) == n
    cl = [np.repeat(np.arange(n), n)]
    for i in range(k):
        cl.append(np.array([idx[add(g, r[i])] for r in rows for g in G]))
    return n, cl

def net_from_qdm(mods, rows, u, shuffle=None):
    """(m,k;1,1;u)-quasi-difference matrix -> k-net of order m+u; hole filled with lines of slope over F_u"""
    G = list(product(*map(range, mods)))
    idx = {g: i for i, g in enumerate(G)}
    m, k = len(G), len(rows[0])
    tup = lambda v: v if isinstance(v, tuple) else (v,)
    norm = [[None if v is None else tuple(a % q for a, q in zip(tup(v), mods)) for v in r] for r in rows]
    sub = lambda a, b: tuple((x - y) % q for x, y, q in zip(a, b, mods))
    for i, j in combinations(range(k), 2):
        d = [sub(r[i], r[j]) for r in norm if r[i] is not None and r[j] is not None]
        assert len(d) == m and len(set(d)) == m
    seen = [0] * k
    names = [list(range(u)) if shuffle is None else [int(x) for x in shuffle.permutation(u)] for _ in range(k)]
    pts = []
    for r in norm:
        lab = []
        for i, v in enumerate(r):
            if v is None:
                lab.append(m + names[i][seen[i]]); seen[i] += 1
            else:
                lab.append(v)
        for g in G:
            pts.append([v if isinstance(v, int) else idx[tuple((a + b) % q for a, b, q in zip(v, g, mods))] for v in lab])
    assert seen == [u] * k
    if u == 1:
        pts.append([m] * k)
    else:                                         # u prime, k <= u + 1
        for x in range(u):
            for y in range(u):
                pts.append([m + x] + [m + (y + s * x) % u for s in range(k - 1)])
    P = np.array(pts)
    return m + u, [P[:, i] for i in range(k)]

# ---------- ranks ----------
def rank2(n, cl):                                 # F_2: lines as bit vectors
    piv = {}
    for c in cl:
        for a in range(n):
            v = 0
            for pt in np.flatnonzero(c == a):
                v |= 1 << int(pt)
            while v:
                h = v.bit_length()
                if h not in piv:
                    piv[h] = v; break
                v ^= piv[h]
    return len(piv)

def rankp(n, cl, p):                              # F_p: row elimination on lines x points
    A = np.zeros((n * len(cl), n * n), dtype=np.int32)
    for i, c in enumerate(cl):
        A[i * n + c, np.arange(n * n)] = 1
    r = 0
    while len(A):
        nz = A.any(axis=1)
        A = A[nz]
        if not len(A):
            break
        j = int(np.flatnonzero(A[0])[0])
        piv = A[0] * pow(int(A[0, j]), -1, p) % p
        r += 1
        A = A[1:]
        t = np.flatnonzero(A[:, j])
        A[t] = (A[t] - np.outer(A[t, j], piv)) % p
    return r

def stages(tag, n, cl, p, full=False):
    verify_net(n, cl)
    assert n % p == 0 and n % (p * p) != 0
    t0 = time.time()
    k = len(cl)
    dim = {(): 0}
    for s in range(1, k + 1):
        for K in combinations(range(k), s):
            sub = [cl[i] for i in K]
            dim[K] = s * n - (rank2(n, sub) if p == 2 else rankp(n, sub, p))
    viol, mx = [], -99
    for K, d in dim.items():
        for i in K:
            e = d - dim[tuple(x for x in K if x != i)] - (len(K) - 1)
            mx = max(mx, e)
            if e > 0:
                viol.append((K, i, e))
    top = tuple(range(k))
    print(f"{tag:14s} n={n:3d} k={k:2d} p={p:2d} dimN={dim[top]:3d} rank={k*n-dim[top]:4d} "
          f"violating pairs={len(viol):2d} max excess={mx:2d}  [{time.time()-t0:.1f}s]", flush=True)
    if full:
        for s in range(1, k + 1):
            vals = {}
            for K in combinations(range(k), s):
                vals[dim[K]] = vals.get(dim[K], 0) + 1
            print("   ", s, "classes:", ", ".join(f"rank {s*n-d} = {s}n-{d} ({c} subsets)" for d, c in sorted(vals.items())))
        for K, i, e in viol:
            print("    violation: classes", K, "omit", i, "excess", e,
                  "rank difference", n - (dim[K] - dim[tuple(x for x in K if x != i)]), "conjectured >=", n - len(K) + 1)
    return dim

def transversals(n, L):
    """sets of n cells, one per row, column and symbol of every square"""
    cell = [[(1 << c, *[1 << S[r][c] for S in L]) for c in range(n)] for r in range(n)]
    out, nodes = [], 0
    M = [[sum(b << (n * j) for j, b in enumerate(x)) for x in row] for row in cell]
    def go(r, used, ch):
        nonlocal nodes
        nodes += 1
        if r == n:
            out.append(tuple(ch)); return
        for c in range(n):
            if not used & M[r][c]:
                go(r + 1, used | M[r][c], ch + [c])
    go(0, 0, [])
    return out, nodes

# ---------- cases ----------
def dm(name):
    if name == "DM12":
        return net_from_dm((2, 6), lit("DM_12_6_1", "M"))
    if name == "DM21":
        R = [[0] * 6]
        for col in zip(*lit("DM_21_6_1", "M")):
            R += [list(col[i:] + col[:i]) + [0] for i in range(5)]
        return net_from_dm((21,), R)
    if name == "DM24":                            # digits: (mod 3)(mod 2)(mod 2)(mod 2)
        t = re.search(r"M = \((.*?)\)", body("DM_24_8_1"), re.S).group(1)
        w = [tuple(map(int, x)) for x in re.findall(r"\d{4}", t)]
        M = [w[12 * i:12 * i + 12] for i in range(8)]
        R = []
        for col in zip(*M):
            R.append(list(col))
            # row i is translated by (z3; z2, x, y) with i = 4*z2 + 2*x + y
            R.append([(a, (b + i // 4) % 2, (c + i // 2 % 2) % 2, (d + i % 2) % 2) for i, (a, b, c, d) in enumerate(col)])
        return net_from_dm((3, 2, 2, 2), R)
    if name == "DM28":
        R = [[(0, 0, 0)] * 6]
        for col in zip(*lit("DM_28_6_1", "M")):
            a, b, c, d, e, f = [(x // 2, x % 2, y) for x, y in col]
            R += [[a, b, c, d, e, f], [b, c, a, f, d, e], [c, a, b, e, f, d]]
        return net_from_dm((2, 2, 7), R)
    if name == "DM33":
        R = lit("DM_33_6_1", "Mb")
        for col in zip(*lit("DM_33_6_1", "M")):
            v = list(col)
            for _ in range(5):
                R.append(v)
                a, b, c, d, e, f = v
                v = [4 * x % 33 for x in (e, a, b, c, d, f)]
        return net_from_dm((33,), R)
    if name == "DM35":
        return net_from_dm((35,), [list(c) for c in zip(*lit("DM_35_6_1", "M"))])
    if name == "DM39":
        R = [[0] * 6]
        h = [1, 16, 22, 17, 38, 23]
        R += [h, [-x for x in h]]
        for col in zip(*lit("DM_39_6_1", "M")):
            v = list(col)
            for _ in range(3):
                R += [v, [-x for x in v]]
                a, b, c, d, e, f = v
                v = [16 * x % 39 for x in (c, a, b, f, d, e)]
        return net_from_dm((39,), R)
    if name == "DM45":
        M = lit("DM_45_7_1", "M")
        M = [M[i] + M[5 - i][1:8] for i in range(6)] + [M[6] + M[6][1:8]]
        S = [(0, 1), (2, 0), (1, 2), (2, 1), (1, 0), (0, 2), (0, 0)]
        return net_from_dm((5, 3, 3), [[(x, y + i * s, z + i * t) for (x, y, z), (s, t) in zip(col, S)]
                                       for col in zip(*M) for i in range(3)])

def qdm(name, sh=None):
    mul = lambda c, x, s=0: None if x is None else c * x + s
    R = []
    if name == "QDM19":
        for a, b, c, d, e, f in zip(*lit("QDM_19_6_1_1_1", "M")):
            R += [[a, b, c, d, e, f], [b, c, a, f, d, e], [c, a, b, e, f, d]]
        return net_from_qdm((19,), R, 1, sh)
    if name == "QDM21_5":
        R = lit("QDM_21_5_1_1_1", "Mb")
        for a, b, c, d, e in zip(*lit("QDM_21_5_1_1_1", "M")):
            R += [[a, b, c, d, e], [mul(16, c), mul(16, a), mul(16, b), mul(16, d, 7), mul(16, e, 14)],
                  [mul(4, b), mul(4, c), mul(4, a), mul(4, d, 14), mul(4, e, 7)]]
        return net_from_qdm((21,), R, 1, sh)
    if name == "QDM21_6":
        R = [[0] * 6]
        for col in zip(*lit("QDM_21_6_1_1_5", "M")):
            R += [list(col[i:] + col[:i]) for i in range(6)]
        return net_from_qdm((21,), R, 5, sh)
    if name == "QDM25":
        S = [(1, 1), (2, 1), (1, 0), (4, 0), (3, 4), (4, 4)]
        for col in zip(*lit("QDM_25_6_1_1_5", "M")):
            R += [[None if v is None else (v[0] + i * s, v[1] + i * t) for v, (s, t) in zip(col, S)] for i in range(5)]
        return net_from_qdm((5, 5), R, 5, sh)

def control20():
    """the 5-net of order 20 of section 1 of the README; dim N = 8 and one violating pair"""
    p, a, g = 5, [(0, 0), (1, 0), (0, 1), (1, 1)], [(0, 0), (1, 1), (1, 0), (0, 1)]
    X = [(j, w) for j in product(range(2), repeat=2) for w in range(p)]
    G = [(c, s, z) for c in range(2) for s in range(2) for z in range(p)]       # c^c s^s tau^z
    dot = lambda u, v: (u[0] * v[0] + u[1] * v[1]) % 2
    cl = [np.repeat(np.arange(20), 20)]
    for i in range(4):
        L = []
        for j, w in X:
            eps = (-1) ** dot(a[i], j)
            beta = i * w + ((-1) ** dot(a[3], j) if i == 1 else 0)
            c1, s1, t1 = dot(g[i], j), dot(a[i], j), eps * beta
            for c, s, z in G:                     # tau^z e = e tau^(eps z)
                L.append(G.index(((c + c1) % 2, (s + s1) % 2, ((-1) ** s1 * z + t1) % p)))
        cl.append(np.array(L))
    return 20, cl

def run(name):
    if name == "control20":
        n, cl = control20(); stages(name, n, cl, 5, True)
    elif name == "MOLS14":
        n, L = squares("MOLS_14_4", 4)
        cl = net_from_squares(n, L)
        stages(name, n, cl, 2, True)
        print("    second routine (general F_p elimination, p=2): rank", rankp(n, cl, 2),
              "5-subnets", [rankp(n, cl[:i] + cl[i + 1:], 2) for i in range(6)])
        stages(name, n, cl, 7, True)
        t0 = time.time()
        T, nodes = transversals(n, L)
        print(f"    common transversals of the 4 squares: {len(T)} (search nodes {nodes}, {time.time()-t0:.1f}s); a seventh class needs 14 disjoint ones")
    elif name.startswith("MOLS"):
        n = int(name[4:])
        if n == 10:
            L = []
            for t in re.findall(r"Matrix\((\[\[.*?\]\])\)", body("MOLS_10_2"), re.S):
                L.append(ast.literal_eval(re.sub(r"\s+", "", t)))
        else:
            n, L = squares({12: "MOLS_12_5", 15: "MOLS_15_4", 18: "MOLS_18_3"}[n], {12: 5, 15: 4, 18: 3}[n])
        cl = net_from_squares(n, L)
        for p in {10: (2, 5), 12: (3,), 15: (3, 5), 18: (2,)}[n]:
            stages(name, n, cl, p)
    elif name.startswith("DM"):
        n, cl = dm(name)
        for p in (2, 3, 5, 7, 11, 13):
            if n % p == 0 and n % (p * p):
                stages(name, n, cl, p)
    else:
        n, cl = qdm(name)
        for p in (2, 3, 5, 11, 13):
            if n % p == 0 and n % (p * p):
                stages(name, n, cl, p)

ALL = ["control20", "MOLS14", "MOLS10", "MOLS12", "MOLS15", "MOLS18", "QDM19", "QDM21_5", "QDM21_6", "QDM25",
       "DM12", "DM21", "DM24", "DM28", "DM33", "DM35", "DM39", "DM45"]
if __name__ == "__main__":
    for nm in sys.argv[1:] or ALL:
        run(nm)
