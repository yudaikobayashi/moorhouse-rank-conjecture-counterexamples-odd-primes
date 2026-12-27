"""Theorem 11(a) on small cases, by complete search: a group of order n = 2 (mod 4) has no orthomorphism
(no bijection u with x -> x^-1 u(x) bijective), hence no difference matrix with three rows.
Orthomorphisms are counted normalised, u(1) = 1; the counts of the controls can be compared with Table 2 of
Evans (2013): 19 for Z_7 (the table lists GF(7)^+ with 19), 2 for Z_2 x Z_2, 6336 for the dihedral group of order 12.
Groups: cyclic and dihedral of orders 6, 10, 14; controls with orthomorphisms: Z_7, Z_2 x Z_2, the dihedral
group of order 12, and the non-abelian group of order 21 (the search stops at the first one found)."""
import sys
sys.setrecursionlimit(10000)


def cyclic(n):
    G = list(range(n))
    return G, (lambda a, b: (a + b) % n)


def dihedral(m):          # order 2m: (e, z), (e, z)(e', z') = (e + e', (-1)^e' z + z')
    G = [(e, z) for e in range(2) for z in range(m)]
    return G, (lambda a, b: ((a[0] + b[0]) % 2, ((-1) ** b[0] * a[1] + b[1]) % m))


def klein():
    G = [(a, b) for a in range(2) for b in range(2)]
    return G, (lambda a, b: ((a[0] + b[0]) % 2, (a[1] + b[1]) % 2))


def frob21():
    G = [(h, z) for h in range(3) for z in range(7)]
    return G, (lambda a, b: ((a[0] + b[0]) % 3, (pow(2, b[0], 7) * a[1] + b[1]) % 7))


def count_orthomorphisms(G, mul, first_only=False):
    n = len(G)
    idx = {g: k for k, g in enumerate(G)}
    e = next(g for g in G if all(mul(g, h) == h for h in G))
    inv = {g: next(h for h in G if mul(g, h) == e) for g in G}
    # T[x][y] = index of x^-1 y
    T = [[idx[mul(inv[x], y)] for y in G] for x in G]
    count = 0
    nodes = 0
    used_y = [False] * n
    used_d = [False] * n

    def rec(x):
        nonlocal count, nodes
        if x == n:
            count += 1
            return first_only
        for y in (range(n) if x else [idx[e]]):      # normalised: u(1) = 1 (x -> u(x)c is again an orthomorphism)
            if not used_y[y] and not used_d[T[x][y]]:
                nodes += 1
                used_y[y] = used_d[T[x][y]] = True
                stop = rec(x + 1)
                used_y[y] = used_d[T[x][y]] = False
                if stop:
                    return True
        return False

    rec(0)
    return count, nodes


for name, (G, mul), first in [
    ("Z_6", cyclic(6), False), ("dihedral, order 6", dihedral(3), False),
    ("Z_10", cyclic(10), False), ("dihedral, order 10", dihedral(5), False),
    ("Z_14", cyclic(14), False), ("dihedral, order 14", dihedral(7), False),
    ("control Z_7", cyclic(7), False), ("control Z_2 x Z_2", klein(), False),
    ("control dihedral, order 12", dihedral(6), False), ("control Z_7 x| Z_3 (first only)", frob21(), True),
]:
    c, nodes = count_orthomorphisms(G, mul, first)
    print("%-34s order %2d: normalised orthomorphisms %s %d   (search nodes %d)" % (name, len(G), ">=" if first else "=", c, nodes), flush=True)
