"""Independent check of section 6.3 (Theorem 5): the (r+1)-nets of order 2^m p with
k_2 = eps_4 and all other k_i = 0, all sets of classes, every stage.

usage: python check_extensions.py m p r       (r <= min(2^m, p) rows)

Net axioms on the incidence matrix M; a basis R of all relations (R M = 0, size checked
against rank M). dim N of a set C of classes is the dimension of the relations that vanish
outside C. For n <= 40 every dimension is also computed by a separate elimination of the
rows of C. The result is compared with the formulas of Theorem 5.
"""
import sys
from itertools import combinations
from collections import Counter
from check_family import Family, rank_mod
import numpy as np

def left_kernel(M, p):
    A = np.hstack([M % p, np.eye(M.shape[0], dtype=np.int32)]).astype(np.int32)
    w, r = M.shape[1], 0
    for c in range(w):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        A[r, c:] = A[r, c:] * pow(int(A[r, c]), -1, p) % p
        rows = r + 1 + np.nonzero(A[r + 1:, c])[0]
        A[rows, c:] = (A[rows, c:] - np.outer(A[rows, c], A[r, c:])) % p
        r += 1
        if r == A.shape[0]:
            break
    return r, A[r:, w:]

def formula(A, inf):
    """A: set of row numbers 1..r"""
    a = len(A)
    f = lambda s: s * s // 4
    C2 = lambda s: s * (s - 1) // 2
    if a == 0:
        return 0
    if a <= 2:
        return a if inf else a - 1
    if 2 not in A:
        return a + 2 * f(a - 1) if inf else C2(a)
    if 4 not in A:
        return a + 2 * f(a - 2) if inf else a - 1 + C2(a - 2)
    return a + 2 * f(a - 2) + 2 if inf else 2 * a - 3 + C2(a - 3)

def main():
    m, p, r = map(int, sys.argv[1:4])
    fam = Family(m, p)
    q, n = fam.q, fam.n
    assert 4 <= r <= min(q, p)
    mu, lam = list(range(r)), list(range(r))
    zero = [0] * q
    k = [[fam.eps[fam.fmul(mu[3], j)] for j in range(q)] if i == 1 else zero for i in range(r)]
    M = fam.incidence(fam.rows(mu, lam, k))
    fam.check_net(M)
    rank, R = left_kernel(M, p)
    assert not ((R.astype(np.int64) @ M) % p).any() and rank_mod(R, p) == R.shape[0] == (r + 1) * n - rank
    D = {}
    for size in range(1, r + 2):
        for C in combinations(range(r + 1), size):
            out = [c for c in range(r + 1) if c not in C]
            d = R.shape[0]
            if out:
                d -= rank_mod(np.hstack([R[:, c * n:(c + 1) * n] for c in out]), p)
            if n <= 40:
                L = np.concatenate([np.arange(c * n, (c + 1) * n) for c in C])
                assert d == size * n - rank_mod(M[L], p)
            assert d == formula({c + 1 for c in C if c < r}, r in C), (C, d)
            D[C] = d
    name = lambda c: "inf" if c == r else str(c + 1)
    print(f"n = {n} = 2^{m}*{p}: {r+1}-net, axioms checked, p-rank {rank} = {r+1}n - {R.shape[0]}; "
          f"dim N of all {len(D)} sets of classes agrees with Theorem 5")
    pairs = [(C, i) for C in D if len(C) > 1 for i in C]
    ex = {(C, i): D[C] - D[tuple(c for c in C if c != i)] - (len(C) - 1) for C, i in pairs}
    print("   k | pairs (k-subnet, class) | violations | rank k-subnet | rank (k-1)-subnet | difference | conjectured >=")
    for size in range(3, r + 2):
        tot = [key for key in pairs if len(key[0]) == size]
        bad = [key for key in tot if ex[key] > 0]
        s = f"   {size} | {len(tot)} | {len(bad)}"
        for a, b in sorted({(size * n - D[C], (size - 1) * n - D[tuple(c for c in C if c != i)]) for C, i in bad}):
            s += f" | {a} | {b} | {a-b} | {n-size+1}"
        print(s)
        for C, i in bad:
            assert ex[C, i] == 1 and size % 2 == 1 and r in C and i == 3 and 1 in C
        assert len(bad) == (0 if size % 2 == 0 or size < 5 else
                            len(list(combinations(range(r - 2), size - 3))))
    bad = [key for key in pairs if ex[key] > 0]
    if len(bad) <= 6:
        for C, i in bad:
            print("   violating: {" + ", ".join(map(name, C)) + "}, omit " + name(i))
    print(flush=True)

if __name__ == "__main__":
    main()
