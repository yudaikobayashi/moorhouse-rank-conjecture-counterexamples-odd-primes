"""Linear algebra over F_p for the checks of this folder (numpy, exact integer arithmetic mod p)."""
import numpy as np


def rref(M, p):
    """Reduced row echelon form mod p. Returns (R, pivot_columns)."""
    A = np.array(M, dtype=np.int64) % p
    rows, cols = A.shape
    piv = []
    r = 0
    for c in range(cols):
        if r == rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy()
        col[r] = 0
        idx = np.nonzero(col)[0]
        if len(idx):
            A[idx] = (A[idx] - np.outer(col[idx], A[r])) % p
        piv.append(c)
        r += 1
    return A[:r], piv


def rank(M, p):
    M = np.array(M, dtype=np.int64)
    if M.size == 0:
        return 0
    return len(rref(M, p)[1])


def nullspace(M, p):
    """Basis (as rows) of {v : M v = 0} mod p."""
    M = np.array(M, dtype=np.int64)
    cols = M.shape[1]
    R, piv = rref(M, p)
    free = [c for c in range(cols) if c not in set(piv)]
    B = np.zeros((len(free), cols), dtype=np.int64)
    for k, f in enumerate(free):
        B[k, f] = 1
        for r, c in enumerate(piv):
            B[k, c] = (-R[r, f]) % p
    return B


def selftest():
    rng = np.random.default_rng(1)
    for p in (2, 3, 7, 11):
        for _ in range(20):
            a, b = rng.integers(1, 9, 2)
            M = rng.integers(0, p, (a, b))
            N = nullspace(M, p)
            assert not ((M @ N.T) % p).any()
            assert len(N) + rank(M, p) == b
            assert rank(N, p) == len(N)
            assert rank(M, p) == rank(M.T, p)
    return True


if __name__ == "__main__":
    print("self-test of ff.py:", selftest())
