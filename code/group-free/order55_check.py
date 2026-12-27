"""Five rows over G = Z_11 x| Z_5 (order 55) from the family of [N1, Section 4] with R = F_5:
   u_i(j, w) = (mu_i j) tau^( theta(mu_i j) (lambda_i w + k_i(j)) ),   j in F_5, w in F_11,
with mu = (1, 0, 2, 3, 4), pairwise distinct lambda_i and three kinds of k_i:
   k = 0;  k_i(j) = t_i / theta(mu_0 j)  (the shape of [N1, Theorem 4']);  k_i random.
For each matrix: group axioms, difference-matrix property, net axioms of the 6-net (five rows and the centre
class), d(S) for all 64 sets of classes and every stage, for p = 11 and for p = 5."""
import random
import nets

P, D, TH = 11, 5, 3          # theta(h) = 3^h has order 5 in F_11^*
G = [(h, z) for h in range(D) for z in range(P)]
theta = lambda h: pow(TH, h % D, P)
assert sorted({theta(h) for h in range(D)}) == [1, 3, 4, 5, 9]


def mul(a, b):
    return ((a[0] + b[0]) % D, (theta(b[0]) * a[1] + b[1]) % P)


def inv(a):
    for b in G:
        if mul(a, b) == (0, 0):
            return b


assert all(mul(mul(a, b), c) == mul(a, mul(b, c)) for a in G for b in G for c in G)
assert any(mul(a, b) != mul(b, a) for a in G for b in G)
print("group of order 55: associative, non-abelian: True")

X = [(j, w) for j in range(D) for w in range(P)]
mu = [1, 0, 2, 3, 4]
rng = random.Random(55)
n = 55
labels = ["row%d" % i for i in range(5)] + ["centre"]


def rows_of(lam, k):
    return [[((mu[i] * j) % D, (theta(mu[i] * j) * (lam[i] * w + k[i][j])) % P) for (j, w) in X] for i in range(5)]


cases = []
for trial in range(2):
    lam = rng.sample(range(P), 5)
    cases.append(("k = 0", lam, [[0] * D for _ in range(5)]))
for trial in range(2):
    lam = [0] + rng.sample(range(1, P), 4)
    t = [0] + [rng.randrange(P) for _ in range(4)]
    cases.append(("k_i = t_i / theta(mu_0 j), t = %s" % t, lam,
                  [[(t[i] * pow(theta(mu[0] * j), -1, P)) % P for j in range(D)] for i in range(5)]))
for trial in range(2):
    lam = rng.sample(range(P), 5)
    cases.append(("k random", lam, [[rng.randrange(P) for _ in range(D)] for _ in range(5)]))

for name, lam, k in cases:
    rows = rows_of(lam, k)
    assert nets.is_difference_matrix(rows, mul, inv, G)
    classes = nets.dm_net(rows, mul, G)
    assert nets.check_net(classes, n)
    print("%s, lambda = %s: difference matrix and net axioms hold" % (name, lam), flush=True)
    for p in (11, 5):
        d = nets.report("    6-net of order 55", classes, n, p, labels, direct=[tuple(range(6)), (0, 1, 2, 3, 4)])
        print("        d(five rows) = %d, d(five rows and centre) = %d" % (d[(0, 1, 2, 3, 4)], d[tuple(range(6))]), flush=True)
