# Central translations of the Howard-Myrvold 4-net of order 10: collineations fixing every
# parallel class and every line of one class i ("direction i").  In coordinates (s, t) =
# (line of class i, line of class a) such a map is (s, t) -> (s, pi(t)); for another class b with
# line function F_b(s, t) we need F_b(s, pi(t)) = beta(F_b(s, t)).  pi(t0) = c determines beta and
# then pi, so there are at most 10 candidates per direction.
import itertools
from hm_structure import coord, n

for i in range(4):
    others = [c for c in range(4) if c != i]
    a, rest = others[0], others[1:]
    F = {b: [[None] * n for _ in range(n)] for b in rest}
    for co in coord:
        for b in rest:
            F[b][co[i]][co[a]] = co[b]
    found = []
    for c in range(n):
        ok, pi = True, None
        b = rest[0]
        beta = {F[b][s][0]: F[b][s][c] for s in range(n)}
        if len(set(beta.values())) < n:
            continue
        inv0 = {F[b][0][t]: t for t in range(n)}
        pi = [inv0[beta[F[b][0][t]]] for t in range(n)]
        if sorted(pi) != list(range(n)):
            continue
        for bb in rest:
            be = {}
            for s in range(n):
                for t in range(n):
                    v, w = F[bb][s][t], F[bb][s][pi[t]]
                    if be.setdefault(v, w) != w:
                        ok = False
            if not ok:
                break
        if ok:
            found.append(pi)
    print('direction class %d: %d central translations (identity included): %s' % (i, len(found), found))
