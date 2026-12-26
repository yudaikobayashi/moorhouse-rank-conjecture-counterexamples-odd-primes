# Linear algebra over F_p (p prime), written from scratch for the second recheck.
# Dense Gaussian elimination with numpy int64; all entries kept in 0..p-1.
import numpy as np


def rref(M, p):
    """Reduced row echelon form of M over F_p. Returns (R, pivots), R has len(pivots) rows."""
    A = np.array(M, dtype=np.int64) % p
    if A.ndim != 2 or A.size == 0:
        return A.reshape(0, A.shape[1] if A.ndim == 2 else 0), []
    m, n = A.shape
    piv = []
    r = 0
    for c in range(n):
        if r == m:
            break
        nz = np.flatnonzero(A[r:, c])
        if nz.size == 0:
            continue
        k = r + int(nz[0])
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv) % p
        rows = np.flatnonzero(A[:, c])
        rows = rows[rows != r]
        if rows.size:
            A[np.ix_(rows, np.arange(c, n))] = (A[np.ix_(rows, np.arange(c, n))]
                                                - np.outer(A[rows, c], A[r, c:])) % p
        piv.append(c)
        r += 1
    return A[:r], piv


def rank(M, p):
    M = np.asarray(M)
    if M.size == 0:
        return 0
    return len(rref(M, p)[1])


def nullspace(M, p):
    """Basis (rows) of {v : M v = 0} over F_p."""
    M = np.asarray(M, dtype=np.int64)
    n = M.shape[1]
    if M.shape[0] == 0:
        return np.eye(n, dtype=np.int64)
    R, piv = rref(M, p)
    free = [c for c in range(n) if c not in set(piv)]
    B = np.zeros((len(free), n), dtype=np.int64)
    for t, f in enumerate(free):
        B[t, f] = 1
        for k, c in enumerate(piv):
            B[t, c] = (-R[k, f]) % p
    return B


def selftest():
    rng = np.random.default_rng(1)
    for p in (2, 3, 5, 7, 13):
        for _ in range(30):
            m, n = rng.integers(1, 12, size=2)
            r = rng.integers(0, min(m, n) + 1)
            A = rng.integers(0, p, size=(m, r)) @ rng.integers(0, p, size=(r, n)) % p
            N = nullspace(A, p)
            assert (A @ N.T % p == 0).all()
            assert rank(A, p) + N.shape[0] == n
            assert rank(A, p) <= r
    return True


if __name__ == "__main__":
    print("selftest", selftest())
