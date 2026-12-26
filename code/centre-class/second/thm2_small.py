# Second recheck: Theorems 1, 2, 3 against incidence-matrix ranks on small nets,
# orders 20, 28 (dihedral, d = 2), 21, 39 (Z_p x| Z_3, d = 3), and a control with d = 1.
import time
import numpy as np
from mynet import Group, Net, is_dm, family_rows, extend_rows_mrv as extend_rows, all_dims, theorem_checks

t0 = time.time()
rng = np.random.default_rng(20261227)
total = [0, 0, 0]


def log(s):
    print(s, flush=True)


def run(name, G, U):
    assert is_dm(G, U), name
    net = Net(G, U)
    assert net.axioms(), name
    info, D = all_dims(net, direct=True)  # every d(S) from its own incidence matrix as well
    log(f"{name}: n={G.n} p={G.p} rows={len(U)} dim N(all classes)={D}")
    m, pr, se = theorem_checks(G, U, info, log, "  " + name)
    total[0] += m; total[1] += pr; total[2] += se
    # report the stages that fail
    R = len(U)
    for S, dS in info.items():
        if isinstance(S, tuple):
            continue
        for c in S:
            T = S - {c}
            if T and dS - info[T] > len(S) - 1:
                log(f"    violation: classes {sorted(S)} ({R} = inf), omit {c}: increment {dS - info[T]} > {len(S) - 1}")


# F_4 = {a + b w}, index a + 2b, w^2 = w + 1
def f4mul(x, y):
    a, b = x & 1, x >> 1
    c, d = y & 1, y >> 1
    # (a + b w)(c + d w) = ac + (ad + bc) w + bd w^2 = (ac + bd) + (ad + bc + bd) w
    return ((a * c + b * d) % 2) | (((a * d + b * c + b * d) % 2) << 1)


F4add = [[x ^ y for y in range(4)] for x in range(4)]
F4mul = [[f4mul(x, y) for y in range(4)] for x in range(4)]
for p in (5, 7):
    eps = [1 if (x >> 1) == 0 else p - 1 for x in range(4)]  # non-trivial character of (F_4, +)
    G = Group(p, F4add, eps)
    mus = [0, 1, 2, 3]
    lams = [0, 1, 2, 3]
    # [CE, section 6.3]: k at the second row = eps(mu_4 j), the others 0
    ks = [[0] * 4, [eps[F4mul[mus[3]][j]] for j in range(4)], [0] * 4, [0] * 4]
    run(f"order {4*p} dihedral, CE net", G, family_rows(G, F4add, F4mul, mus, lams, ks))
    for trial in range(2):
        ks = [list(rng.integers(0, p, 4)) for _ in range(4)]
        lams = list(rng.permutation(p)[:4])
        run(f"order {4*p} dihedral, random k (trial {trial})", G, family_rows(G, F4add, F4mul, mus, lams, ks))
    # random difference matrix over the dihedral group: constant row, identity row, two searched rows
    U = [[0] * G.n, list(range(G.n))]
    for _ in range(2):
        u = extend_rows(G, U, rng, node_limit=20000, tries=10)
        if u is None:
            break
        U.append(u)
    run(f"order {4*p} dihedral, searched rows", G, U)

# Z_p x| Z_3 with theta(a) = w^a, w of order 3 mod p
F3add = [[(x + y) % 3 for y in range(3)] for x in range(3)]
F3mul = [[(x * y) % 3 for y in range(3)] for x in range(3)]
for p, w in ((7, 2), (13, 3)):
    for dname, th in (("d=3", [pow(w, a, p) for a in range(3)]), ("d=1 control", [1, 1, 1])):
        G = Group(p, F3add, th)
        for trial in range(2):
            # three rows of the family (mu = 0, 1, 2): by the counting argument of the note, section 7,
            # this 4-net has no transversal, so it is not extended
            ks = [list(rng.integers(0, p, 3)) for _ in range(3)]
            lams = list(rng.permutation(p)[:3])
            run(f"order {3*p} {dname}, three family rows (trial {trial})", G,
                family_rows(G, F3add, F3mul, [0, 1, 2], lams, ks))
        # two family rows and searched rows
        ks = [list(rng.integers(0, p, 3)) for _ in range(2)]
        U = family_rows(G, F3add, F3mul, [0, 1], list(rng.permutation(p)[:2]), ks)
        for _ in range(3):
            u = extend_rows(G, U, rng, node_limit=20000, tries=10)
            if u is None:
                break
            U.append(u)
        run(f"order {3*p} {dname}, two family rows + searched rows", G, U)
        # searched from scratch: constant row, identity row, then searched rows
        U = [[0] * G.n, list(range(G.n))]
        for _ in range(4):
            u = extend_rows(G, U, rng, node_limit=20000, tries=10)
            if u is None:
                break
            U.append(u)
        run(f"order {3*p} {dname}, searched rows", G, U)

log(f"TOTAL: sets {total[2]}, pairs {total[1]}, mismatches {total[0]}")
log("time %.1fs" % (time.time() - t0))
