"""Linear algebra over F_p (own implementation, numpy, one thread)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np


def rref(M, p):
    """Reduced row echelon form of M over F_p. Returns (R, pivot_columns); R has rank rows."""
    A = np.array(M, dtype=np.int64) % p
    nr, nc = A.shape
    piv = []
    r = 0
    for c in range(nc):
        if r == nr:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        rows = np.nonzero(A[:, c])[0]
        rows = rows[rows != r]
        if rows.size:
            A[rows] = (A[rows] - np.outer(A[rows, c], A[r])) % p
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
    nc = M.shape[1]
    R, piv = rref(M, p)
    free = [c for c in range(nc) if c not in set(piv)]
    B = np.zeros((len(free), nc), dtype=np.int64)
    for t, f in enumerate(free):
        B[t, f] = 1
        for row, c in enumerate(piv):
            B[t, c] = (-R[row, f]) % p
    return B


def span_dim(rows, p):
    rows = np.asarray(rows)
    if rows.size == 0:
        return 0
    return rank(rows, p)


def intersect_coord_zero(B, cols_zero, p):
    """Given basis rows B of a space S, basis of {v in S : v[cols_zero] = 0}."""
    B = np.asarray(B, dtype=np.int64)
    if B.shape[0] == 0 or len(cols_zero) == 0:
        return B.copy()
    C = nullspace(B[:, cols_zero].T, p)   # coefficient vectors a with a B[:,cols] = 0
    if C.shape[0] == 0:
        return np.zeros((0, B.shape[1]), dtype=np.int64)
    return (C @ B) % p
