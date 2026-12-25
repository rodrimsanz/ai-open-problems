"""Independent SAT check that no 9-qubit phase polynomial with <= 23 T gates implements the GF(8) multiplier.

Written apart from tcount/ and scripts/: own symmetry group, orbit split and CNF; CaDiCaL 1.9.5 via pysat.
No proof is written, so this is a cross-check of the certified run of scripts/06, not a certificate.
Usage: python sat_le23.py [T] (default T = 23; one instance per orbit covers every size <= T).
"""
import itertools
import sys
import time

from pysat.formula import IDPool
from pysat.solvers import Solver

from circuits import cubic_monomials, product_table, reduction_columns, target

POLY, N, NV = 0b1011, 3, 9


def mul(x, y):
    return product_table(reduction_columns(POLY), N)[x][y]


def lin(cols, v):
    """Apply the linear map with column images cols to the bitmask v."""
    r = 0
    for k, col in enumerate(cols):
        if (v >> k) & 1:
            r ^= col
    return r


def inverse(cols):
    n = len(cols)
    return next(list(c) for c in itertools.product(range(1, 1 << n), repeat=n)
                if all(lin(cols, lin(c, 1 << i)) == 1 << i for i in range(n)))


def transpose(cols):
    return [sum(((cols[j] >> i) & 1) << j for j in range(len(cols))) for i in range(len(cols))]


def blocks(ma, mb, mc):
    """Substitution (a, b, c) -> (ma a, mb b, mc c) as the images of the 9 unit vectors."""
    return [lin(ma, 1 << i) for i in range(N)] + [lin(mb, 1 << i) << N for i in range(N)] + \
           [lin(mc, 1 << i) << 2 * N for i in range(N)]


def symmetry_group(mons):
    """Closure of: a -> la, b -> mb with c -> (M_lm)^-T c; Frobenius; a <-> b; (a, b, c) -> (G^-1 c, b, G a)
    with G the trace form. Every element is checked to fix C(a, b, c) on all 512 inputs."""
    ident = [1 << i for i in range(N)]
    gens = []
    for lam in range(1, 8):
        m = [mul(lam, 1 << i) for i in range(N)]
        gens += [blocks(m, ident, inverse(transpose(m))), blocks(ident, m, inverse(transpose(m)))]
    fro = [mul(1 << i, 1 << i) for i in range(N)]
    gens.append(blocks(fro, fro, inverse(transpose(fro))))
    swap_ab = [1 << (N + i) for i in range(N)] + [1 << i for i in range(N)]
    gens.append(swap_ab + [1 << (2 * N + i) for i in range(N)])

    def trace(u):
        s, w = 0, u
        for _ in range(N):
            s, w = s ^ w, mul(w, w)
        return s & 1
    gram = [sum(trace(mul(1 << i, 1 << j)) << j for j in range(N)) for i in range(N)]
    gi = inverse(gram)
    gens.append([lin(gram, 1 << i) << 2 * N for i in range(N)] + [1 << (N + i) for i in range(N)] +
                [lin(gi, 1 << i) for i in range(N)])
    group, frontier = {tuple(1 << k for k in range(NV))}, [tuple(1 << k for k in range(NV))]
    while frontier:
        new = [tuple(lin(g, e[k]) for k in range(NV)) for e in frontier for g in gens]
        frontier = [e for e in set(new) if e not in group]
        group |= set(frontier)

    def cubic(x):
        return sum(1 for i, j, k in mons if (x >> i) & (x >> j) & (x >> k) & 1) & 1
    assert all(cubic(lin(g, x)) == cubic(x) for g in group for x in range(1 << NV))
    return list(group)


def orbits(group):
    """Orbits of y -> A^T y on nonzero vectors (A^T maps decompositions of C to decompositions of C)."""
    acts = [transpose(list(g)) for g in group]
    seen, orbs = set(), []
    for v in range(1, 1 << NV):
        if v not in seen:
            orb = sorted({lin(a, v) for a in acts})
            seen |= set(orb)
            orbs.append(orb)
    return sorted(orbs, key=lambda o: (len(o), o[0]))


def cnf(t, rep, forbidden, sig):
    """Column 0 = rep; columns 1..t-1 strictly increasing (zero columns allowed, so sizes < t are covered) and
    outside forbidden; sum_j y_j^(x3) = S on all 165 triples al <= be <= ga."""
    pool = IDPool()
    Y = [[pool.id(("y", v, j)) for j in range(t)] for v in range(NV)]
    cls = [[Y[v][0] if (rep >> v) & 1 else -Y[v][0]] for v in range(NV)]
    cls += [[-Y[v][j] if (f >> v) & 1 else Y[v][j] for v in range(NV)]
            for j in range(1, t) for f in forbidden]
    for j in range(1, t - 1):
        eq = pool.id(("eq", j, NV))
        cls.append([eq])
        for v in range(NV - 1, -1, -1):
            u, w, nxt = Y[v][j], Y[v][j + 1], pool.id(("eq", j, v))
            cls += [[-eq, -u, w], [-eq, u, w, nxt], [-eq, -u, -w, nxt]]
            eq = nxt
        cls += [[-eq, -Y[v][j]] for v in range(NV)]             # equal neighbours only if both are zero
    prod = {}
    for j in range(t):
        for a in range(NV):
            prod[(a,), j] = Y[a][j]
        for a, b in itertools.combinations(range(NV), 2):
            p = pool.id(("p", a, b, j))
            cls += [[-p, Y[a][j]], [-p, Y[b][j]], [p, -Y[a][j], -Y[b][j]]]
            prod[(a, b), j] = p
        for a, b, c in itertools.combinations(range(NV), 3):
            q, p = pool.id(("q", a, b, c, j)), prod[(a, b), j]
            cls += [[-q, p], [-q, Y[c][j]], [q, -p, -Y[c][j]]]
            prod[(a, b, c), j] = q
    for tri, val in sig.items():
        lits = [prod[tuple(sorted(set(tri))), j] for j in range(t)]
        acc = lits[0]
        for j, lit in enumerate(lits[1:], 1):
            x = pool.id(("x", tri, j))
            cls += [[-x, acc, lit], [-x, -acc, -lit], [x, -acc, lit], [x, acc, -lit]]
            acc = x
        cls.append([acc] if val else [-acc])
    return cls, Y


def solve(t, rep, forbidden, sig, extra=()):
    cls, Y = cnf(t, rep, forbidden, sig)
    with Solver(name="cadical195", bootstrap_with=cls + list(extra)) as s:
        if not s.solve():
            return None
        model = set(s.get_model())
    return [sum(1 << v for v in range(NV) if Y[v][j] in model) for j in range(t)]


def main():
    t = int(sys.argv[1]) if len(sys.argv) > 1 else 23
    mons = cubic_monomials(product_table(reduction_columns(POLY), N), N)
    sig = target(mons, NV)
    group = symmetry_group(mons)
    orbs = orbits(group)
    print(f"symmetry group of order {len(group)}, orbits of sizes {[len(o) for o in orbs]}")
    for i, orb in enumerate(orbs):
        start = time.time()
        sol = solve(t, orb[0], [v for o in orbs[:i] for v in o], sig)
        print(f"case {i}: decompositions with <= {t} terms that meet orbit {i} first: "
              f"{'none (UNSAT)' if sol is None else sol}, {time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
