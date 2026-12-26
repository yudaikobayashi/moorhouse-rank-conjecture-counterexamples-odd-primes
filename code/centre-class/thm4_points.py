"""Rigorous lower bounds from the construction in the proof of Theorem 4, for explicit points.
For points (lam_i, t_i), i = 1..r-1 (lam_0 = 0, t_0 = 0), and 1 <= k <= d-1, let
  Z_k = {c : sum_i c_i lam_i^b t_i^g = 0 for b >= 1, b + g <= k},
  g_k = rank of c -> (sum_i c_i t_i^g)_{g=0..k} on Z_k  (= dim of the row-0 components P_k-part obtained).
The proof of Theorem 4 exhibits relations giving dim W_{-k} >= g_k and dim W_1^o >= g_{d-1}, so
  inc_{T+inf}(row 0) >= 1 + sum_k g_k + g_{d-1}  (Theorem 2(3)); the allowed value is r."""
import random, sys
import numpy as np
from gf import rank, nullspace

def bound(p, d, lam, t):
    r = len(lam) + 1
    gs = []
    for k in range(1, d):
        cons = [(b, g) for b in range(1, k + 1) for g in range(k + 1 - b)]
        M = np.array([[pow(l, b, p) * pow(tt, g, p) % p for (b, g) in cons] for l, tt in zip(lam, t)])
        Z = nullspace(M.T, p)                      # rows c with c M = 0
        if Z.shape[0] == 0:
            gs.append(0); continue
        A = np.array([[pow(tt, g, p) for g in range(k + 1)] for tt in t])
        gs.append(rank((Z @ A) % p, p))
    return r, gs, 1 + sum(gs) + gs[-1]

out = open("thm4_points.out", "w", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")

# the order-63 example
r, gs, b = bound(7, 3, [1, 2, 3, 4, 5, 6], [0, 0, 0, 1, 1, 2])
say("order 63 (d=3, p=7, r=7): g_k =", gs, "lower bound for the increment", b, "allowed", r, "-> excess >=", b - r)
rng = random.Random(7)
for (d, p, r, ring, size) in [(4, 13, 11, "GR(4,4), |R| = 256, n = 3328", 16), (4, 13, 9, "GR(4,4), n = 3328", 16),
                              (5, 31, 16, "F_25, n = 775", 25), (3, 13, 7, "F_9, n = 117", 9)]:
    best = None
    for _ in range(200):
        lam = rng.sample(range(1, p), r - 1)
        t = [rng.randrange(p) for _ in range(r - 1)]
        rr, gs, b = bound(p, d, lam, t)
        if best is None or b > best[0]:
            best = (b, lam, t, gs)
    b, lam, t, gs = best
    say("d=%d p=%d r=%d (%s; needs r <= %d unit-difference elements): lam=%s t=%s g_k=%s bound %d allowed %d -> excess >= %d"
        % (d, p, r, ring, size, lam, t, gs, b, r, b - r))
