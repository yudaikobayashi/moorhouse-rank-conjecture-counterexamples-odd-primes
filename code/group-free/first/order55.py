# Order 55: G = Z_11 x| Z_5 (d = 5).  Five-row difference matrices of the family of [N1] Theorem 4
# (R = F_5, rows u_i(j, w) = (mu_i j) tau^{theta_i(j)(lambda_i w + k_i(j))}); all stages of the 6-net
# and its subnets for the prime 11, from the incidence matrix.
import random
import numpy as np
from fam import Family, subset_dims, stage_report

rng = random.Random(55)
p, q = 11, 5
for trial in range(6):
    lams = [0] + rng.sample(range(1, p), 4)
    if trial == 0:
        ks = [[0] * q] * 5
    elif trial < 3:                                   # k_i = t_i / theta_0 (the shape that fails for more rows)
        f0 = Family('F5', p, list(range(5)), lams, [[0] * q] * 5)
        ts = [0] + [rng.randrange(p) for _ in range(4)]
        ks = [[(t * pow(f0.thi[0][j], p - 2, p)) % p for j in range(q)] for t in ts]
    else:
        ks = [[0] * q] + [[rng.randrange(p) for _ in range(q)] for _ in range(4)]
    fam = Family('F5', p, list(range(5)), lams, ks)
    fam.check_difference_matrix()
    B = fam.incidence_relations()
    d = subset_dims(B, 6, 55, p)
    dK = {K: d[K] for K in range(1 << 5)}
    dKinf = {K: d[K | 32] for K in range(1 << 5)}
    viol, mx = stage_report(dK, dKinf, 5)
    print('trial %d: lambda %s, d(5 rows) = %d, d(5 rows + inf) = %d, largest excess %d, violations %d'
          % (trial, lams, d[31], d[63], mx, len(viol)), flush=True)
