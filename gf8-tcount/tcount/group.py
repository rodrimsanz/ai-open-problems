"""A symmetry group G of the GF(2^m) tensor, acting on parity vectors y in F2^{3m}, and its orbits.

Generators, acting on inputs x = (a, b, c): a -> alpha a and c -> (L_alpha^{-1})^T c; a -> alpha a and
b -> alpha^{-1} b; Frobenius on all three registers; the swap a <-> b; the cycle a -> D c, b -> a, c -> T b
with T the trace-form matrix and D = T^{-1}. A map A on inputs acts on parity vectors by y -> (A^{-1})^T y.
For m = 3 the group has order 882 (scripts/05_symmetry.py; tests/test_group.py checks that every element maps
decompositions to decompositions). The orbits on F2^{3m} minus {0} are sorted lists, ordered by size (ties
keep the order of their smallest element), so case i of the SAT search uses the representative ORBS[i][0].
"""
import functools
import numpy as np
from .field import gfmul

M = 3
N = 3 * M


def mat_of(fun, m):
    """Matrix over F2 of a linear map on GF(2^m) given as a function on ints."""
    A = np.zeros((m, m), dtype=np.uint8)
    for j in range(m):
        v = fun(1 << j)
        for i in range(m):
            A[i, j] = (v >> i) & 1
    return A


def inv2(A):
    """Inverse over F2 (raises StopIteration if A is singular)."""
    n = A.shape[0]
    B = np.concatenate([A % 2, np.eye(n, dtype=np.uint8)], 1)
    r = 0
    for c in range(n):
        p = next(i for i in range(r, n) if B[i, c])
        B[[r, p]] = B[[p, r]]
        for i in range(n):
            if i != r and B[i, c]:
                B[i] ^= B[r]
        r += 1
    return B[:, n:]


def blockdiag(*Ms):
    n = sum(A.shape[0] for A in Ms)
    R = np.zeros((n, n), dtype=np.uint8)
    o = 0
    for A in Ms:
        k = A.shape[0]
        R[o:o + k, o:o + k] = A
        o += k
    return R


def generators(m=M):
    """The five generators as 3m x 3m matrices over F2 acting on inputs x = (a, b, c)."""
    def mul(x, y):
        return gfmul(x, y, m)

    def order(g):
        x, k = g, 1
        while x != 1:
            x, k = mul(x, g), k + 1
        return k
    alpha = next(g for g in range(2, 2 ** m) if order(g) == 2 ** m - 1)
    La = mat_of(lambda x: mul(x, alpha), m)
    I = np.eye(m, dtype=np.uint8)
    Fr = mat_of(lambda x: mul(x, x), m)
    gens = {
        'scaleA': blockdiag(La, I, inv2(La).T),
        'scaleAB': blockdiag(La, inv2(La), I),
        'frob': blockdiag(Fr, Fr, inv2(Fr).T),
    }
    n = 3 * m
    sw = np.zeros((n, n), dtype=np.uint8)
    sw[0:m, m:2 * m] = I
    sw[m:2 * m, 0:m] = I
    sw[2 * m:, 2 * m:] = I
    gens['swapAB'] = sw

    def tr(x):
        t = s = x
        for _ in range(m - 1):
            t = mul(t, t)
            s ^= t
        return s
    Tm = np.array([[tr(mul(1 << i, 1 << j)) for j in range(m)] for i in range(m)], dtype=np.uint8)
    D = inv2(Tm)
    cyc = np.zeros((n, n), dtype=np.uint8)
    cyc[0:m, 2 * m:3 * m] = D
    cyc[m:2 * m, 0:m] = I
    cyc[2 * m:3 * m, m:2 * m] = Tm
    gens['cyc'] = cyc % 2
    return gens


def pt_perm(A):
    """The permutation y -> (A^{-1})^T y of F2^n (as a tuple indexed by y)."""
    n = A.shape[0]
    D = inv2(A).T
    perm = [0] * (1 << n)
    for y in range(1, 1 << n):
        v = np.array([(y >> i) & 1 for i in range(n)], dtype=np.uint8)
        w = (D @ v) % 2
        perm[y] = int(sum(int(w[i]) << i for i in range(n)))
    return tuple(perm)


def point_group(m=M):
    """All elements of G as permutations of F2^{3m} (closure of the generators), sorted."""
    gp = [pt_perm(A) for A in generators(m).values()]
    idt = tuple(range(1 << (3 * m)))
    seen = {idt}
    frontier = [idt]
    while frontier:
        nf = []
        for g in frontier:
            for h in gp:
                c = tuple(h[g[y]] for y in range(len(idt)))
                if c not in seen:
                    seen.add(c)
                    nf.append(c)
        frontier = nf
    return sorted(seen)


def orbits(G):
    """Orbits of G on the nonzero vectors, as sorted lists, ordered by size."""
    seen = set()
    orbs = []
    for y in range(1, len(G[0])):
        if y in seen:
            continue
        orb = {y}
        stack = [y]
        while stack:
            z = stack.pop()
            for p in G:
                t = p[z]
                if t not in orb:
                    orb.add(t)
                    stack.append(t)
        seen |= orb
        orbs.append(sorted(orb))
    return sorted(orbs, key=len)


def perm_matrix(g, n):
    """Matrix B over F2 of a linear permutation g of F2^n: column i is g(e_i)."""
    return np.array([[(g[1 << i] >> a) & 1 for i in range(n)] for a in range(n)], dtype=np.int64)


@functools.lru_cache(maxsize=None)
def orbits_for(m):
    """Orbits of the group for GF(2^m) (used by the small GF(4) tests)."""
    return orbits(point_group(m))


G = point_group()
ORBS = orbits(G)
