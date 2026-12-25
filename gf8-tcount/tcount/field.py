"""The GF(2^m) multiplier: signature tensor, exact checks of decompositions, slice ranks, F2 linear algebra.

Qubits are a_0..a_{m-1}, b_0..b_{m-1}, c_0..c_{m-1}. A parity vector y in F2^{3m} is an int bitmask
(bit i = qubit i). A decomposition is a list of such ints.
"""
import itertools
import numpy as np

# modulus for each m: x^2+x+1, x^3+x+1, x^4+x+1, x^5+x^2+1, x^6+x+1
POLY = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011}


def gfmul(x, y, m, poly=None):
    """Product of x and y in GF(2^m) (polynomial basis; an int is a coefficient bitmask)."""
    poly = POLY[m] if poly is None else poly
    r = 0
    for i in range(m):
        if (y >> i) & 1:
            r ^= x << i
    for d in range(2 * m - 2, m - 1, -1):
        if (r >> d) & 1:
            r ^= poly << (d - m)
    return r


def cubic(m, poly=None):
    """Monomials of C(a,b,c) = sum_k c_k (a*b)_k mod 2, as a set of index triples (i, m+j, 2m+k)."""
    triples = set()
    for i in range(m):
        for j in range(m):
            p = gfmul(1 << i, 1 << j, m, poly)
            for k in range(m):
                if (p >> k) & 1:
                    triples ^= {(i, m + j, 2 * m + k)}
    return triples


def entry(triples, a, b, c):
    """Entry S_abc of the signature tensor: 1 iff a, b, c are distinct and x_a x_b x_c is a monomial."""
    t = tuple(sorted((a, b, c)))
    return 1 if len(set(t)) == 3 and t in triples else 0


def dense(n, triples):
    """The signature tensor as an n x n x n 0/1 array (symmetric, zero on repeated indices)."""
    S = np.zeros((n, n, n), dtype=np.int64)
    for t in triples:
        for p in itertools.permutations(t):
            S[p] = 1
    return S


def sig_ok(n, triples, cols):
    """Eq. (1) of the paper: sum_y y_a y_b y_c = S_abc (mod 2) for every multiset {a, b, c}."""
    for a, b, c in itertools.combinations_with_replacement(range(n), 3):
        s = sum(((y >> a) & (y >> b) & (y >> c)) & 1 for y in cols) % 2
        if s != entry(triples, a, b, c):
            return False
    return True


def phase_check(n, triples, cols):
    """Exact check over Z_8 on all 2^n inputs that f(x) = sum_y |y.x| equals 4 C(x) up to a diagonal Clifford.

    The multilinear expansion of f - 4C (mod 8) must have even linear terms, quadratic terms = 0 mod 4 and
    higher terms = 0 mod 8 (these are the phase functions of S and CZ gates)."""
    X = np.arange(1 << n, dtype=np.int64)
    f = np.zeros(1 << n, dtype=np.int64)
    for y in cols:
        v = X & y
        par = np.zeros_like(v)
        while np.any(v):
            par ^= v & 1
            v >>= 1
        f += par
    C = np.zeros(1 << n, dtype=np.int64)
    for (a, b, c) in triples:
        C += ((X >> a) & 1) * ((X >> b) & 1) * ((X >> c) & 1)
    co = (f - 4 * C) % 8
    for i in range(n):                       # Moebius transform: values -> multilinear coefficients
        idx = np.nonzero((X >> i) & 1)[0]
        co[idx] = (co[idx] - co[idx ^ (1 << i)]) % 8
    deg = np.array([bin(int(x)).count('1') for x in X])
    return bool(np.all(co[deg == 1] % 2 == 0) and np.all(co[deg == 2] % 4 == 0)
                and np.all(co[deg >= 3] % 8 == 0))


def rank2(rows):
    """Rank over F2 of a list of int bitmasks."""
    basis = []
    for v in rows:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def row_ints(A):
    """Rows of a 0/1 matrix as int bitmasks (for rank2)."""
    return [int(''.join(str(int(x) & 1) for x in row), 2) for row in A]


def code_weights(n, cols):
    """Weights of the nonzero codewords z^T Y of the row-space code of Theorem 1."""
    return {sum(bin(z & y).count('1') & 1 for y in cols) for z in range(1, 1 << n)}


def code_dim(n, cols):
    """Dimension of the row space of the n x t matrix whose columns are cols."""
    return rank2([sum(((y >> a) & 1) << j for j, y in enumerate(cols)) for a in range(n)])


def slice_ranks(m):
    """Histogram {rank: #z} of the F2-rank of S_z over all z != 0 (Proposition 2 says {2m: 2^{3m}-1})."""
    n = 3 * m
    trip = [set() for _ in range(n)]
    for t in cubic(m):
        for p in itertools.permutations(t):
            trip[p[0]].add((p[1], p[2]))
    hist = {}
    for z in range(1, 1 << n):
        M = [0] * n
        for a in range(n):
            if (z >> a) & 1:
                for (b, c) in trip[a]:
                    M[b] ^= 1 << c
        r = rank2(M)
        hist[r] = hist.get(r, 0) + 1
    return hist


def read_cols(path):
    """Read a decomposition file: whitespace-separated ints (bitmasks); gf4_T17.txt starts with the count."""
    v = [int(x) for x in open(path).read().split()]
    if len(v) == v[0] + 1:
        v = v[1:]
    return v


def reduce_factors(Y):
    """Rows of a 0/1 factor matrix -> array of the nonzero rows of odd multiplicity (pairs cancel mod 2)."""
    cnt = {}
    for y in Y:
        k = tuple(int(v) & 1 for v in y)
        if any(k):
            cnt[k] = cnt.get(k, 0) ^ 1
    return np.array([k for k, v in cnt.items() if v], dtype=np.int64)


def tensor_of(Yr):
    """Signature tensor sum_j y_j (x) y_j (x) y_j mod 2 of the rows of a 0/1 matrix (diagonal included)."""
    Yr = np.asarray(Yr, dtype=np.int64)
    return np.einsum('ja,jb,jc->abc', Yr, Yr, Yr) % 2
