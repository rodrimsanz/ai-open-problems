"""TOHPE and FastTODD (Vandaele, arXiv:2407.08695, Algorithms 2 and 3), implemented from the paper.

A parity table P is a list of distinct nonzero column bitmasks over nv qubits; its length is the T-count.
A move replaces P by P + z y^T (and appends z if |y| is odd), then cancels equal columns in pairs.
"""
import itertools
import random


def popcount(x):
    return bin(x).count("1")


def simplify(P):
    odd = set()
    for col in P:
        odd ^= {col} - {0}
    return list(odd)


class PairIndex:
    """Bit position of each pair (al, be), al <= be, and the lift q(col) = {(al, be) : al, be in col}."""

    def __init__(self, nv):
        self.pos = {pr: k for k, pr in enumerate(itertools.combinations_with_replacement(range(nv), 2))}
        self.nv = nv

    def bit(self, al, be):
        return 1 << self.pos[(min(al, be), max(al, be))]

    def lift(self, col):
        vs = [v for v in range(self.nv) if (col >> v) & 1]
        return sum(self.bit(al, be) for al, be in itertools.combinations_with_replacement(vs, 2))


def echelon(vectors):
    """Reduced echelon basis [(pivot, vector, combination)] of the span, and the combinations giving zero."""
    basis, kernel = [], []
    for j, v in enumerate(vectors):
        comb = 1 << j
        for b, bv, bc in basis:
            if (v >> b) & 1:
                v, comb = v ^ bv, comb ^ bc
        if v == 0:
            kernel.append(comb)
            continue
        b = v.bit_length() - 1
        basis = [(pb, pv ^ v, pc ^ comb) if (pv >> b) & 1 else (pb, pv, pc) for pb, pv, pc in basis]
        basis.append((b, v, comb))
    return basis, kernel


def removed(P, pos, y, z):
    """Columns removed by the move (z, y): Eq. (35) of arXiv:2407.08695."""
    odd = popcount(y) & 1
    val = -odd
    for i, col in enumerate(P):
        j = pos.get(col ^ z)
        if j is not None and j > i:
            val += 2 * (((y >> i) ^ (y >> j)) & 1)
    i = pos.get(z)
    if i is not None:
        yi = (y >> i) & 1
        val += yi + 2 * (1 - yi) * odd
    return val


def move(P, z, y):
    out = [col ^ z if (y >> j) & 1 else col for j, col in enumerate(P)]
    return simplify(out + [z] * (popcount(y) & 1))


def candidates(P):
    zs = set(P) | {P[i] ^ P[j] for i in range(len(P)) for j in range(i + 1, len(P))}
    return list(zs - {0})


def random_sum(gens, rng):
    y = 0
    for g in gens:
        if rng.random() < 0.5:
            y ^= g
    return y


def best_move(P, pos, ys_of_z, rng):
    """Largest number of removed columns over z and the given y's; random tie-break."""
    best, choice = 0.0, None
    for z in candidates(P):
        for y in ys_of_z(z):
            val = removed(P, pos, y, z) + 1e-3 * rng.random()
            if val > best:
                best, choice = val, (z, y)
    return choice


def tohpe(P, pairs, rng):
    """Algorithm 2: y with L y = 0 (Theorem 1 of arXiv:2407.08695), z chosen by the objective."""
    while True:
        _, kernel = echelon([pairs.lift(c) for c in P])
        full = (1 << len(P)) - 1
        ys = set(kernel) | {random_sum(kernel, rng) for _ in range(4 * len(kernel))}
        ys = [y for y in ys if y and (y != full or popcount(y) % 2 == 0)]
        if not ys:
            return P
        pos = {c: i for i, c in enumerate(P)}
        choice = best_move(P, pos, lambda z: ys, rng)
        if choice is None:
            return P
        new = move(P, *choice)
        if len(new) >= len(P):
            return P
        P = new


def fasttodd_ys(pairs, z, unit, kernel, rng, mixes=8):
    """Generators of N(z) = {y : L y in span(X(z), v(z))} (Theorem 6), plus random sums of them."""
    zv = [v for v in range(pairs.nv) if (z >> v) & 1]
    gens = [sum(pairs.bit(al, ga) for al in zv if al != ga) for ga in range(pairs.nv)]
    gens.append(sum(pairs.bit(al, be) for al, be in itertools.combinations_with_replacement(zv, 2)))
    ys, piv = list(kernel), []
    for w in gens:
        r = t = 0
        for k in range(w.bit_length()):
            if (w >> k) & 1:
                r, t = r ^ unit[k][0], t ^ unit[k][1]
        for b, pr, pt in piv:
            if (r >> b) & 1:
                r, t = r ^ pr, t ^ pt
        if r == 0:
            ys.append(t)
        else:
            piv.append((r.bit_length() - 1, r, t))
    ys = [y for y in ys if y]
    return (set(ys) | {random_sum(ys, rng) for _ in range(mixes if ys else 0)}) - {0}


def fasttodd(P, nv, seed=0):
    """Algorithm 3 with random tie-breaks; returns an equivalent parity table."""
    rng = random.Random(seed)
    pairs = PairIndex(nv)
    P = simplify(P)
    rng.shuffle(P)
    while True:
        P = tohpe(P, pairs, rng)
        basis, kernel = echelon([pairs.lift(c) for c in P])
        unit = []
        for k in range(len(pairs.pos)):
            r, t = 1 << k, 0
            for b, bv, bc in basis:
                if (r >> b) & 1:
                    r, t = r ^ bv, t ^ bc
            unit.append((r, t))
        pos = {c: i for i, c in enumerate(P)}
        choice = best_move(P, pos, lambda z: fasttodd_ys(pairs, z, unit, kernel, rng), rng)
        if choice is None:
            return P
        new = move(P, *choice)
        if len(new) >= len(P):
            return P
        P = new
        rng.shuffle(P)
