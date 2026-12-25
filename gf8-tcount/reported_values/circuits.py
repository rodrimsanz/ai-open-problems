"""Input circuits of the reported GF(2^n) T-counts, rebuilt from arXiv:2501.16136 and arXiv:2407.08695 v1.

A linear form, or parity, is an int bitmask over the qubits a_0..a_{n-1}, b_0..b_{n-1}, c_0..c_{n-1}
(bits 0..3n-1); the published generator also has ancillas d_0..d_{n-1} (bits 3n..4n-1).
"""
import itertools

import numpy as np


def popcount(x):
    return bin(x).count("1")


def reduction_columns(poly):
    """x^n mod p, ..., x^(2n-2) mod p as bitmasks: the columns of the reduction matrix Q."""
    n = poly.bit_length() - 1
    cols = []
    for i in range(n - 1):
        r = 1 << (n + i)
        for d in range(n + i, n - 1, -1):
            if (r >> d) & 1:
                r ^= poly << (d - n)
        cols.append(r)
    return cols


def product_table(cols, n):
    """B[x][y] = low part of the polynomial product x*y plus sum_i e_i cols[i], e_i = coefficient of x^(n+i).
    With cols = reduction_columns(p) this is multiplication modulo p."""
    def mul(x, y):
        r = 0
        for i in range(n):
            if (y >> i) & 1:
                r ^= x << i
        out = r & ((1 << n) - 1)
        for i in range(n - 1):
            if (r >> (n + i)) & 1:
                out ^= cols[i]
        return out
    return [[mul(x, y) for y in range(1 << n)] for x in range(1 << n)]


def cubic_monomials(B, n):
    """Triples (i, n+j, 2n+k) of the cubic C(a,b,c) = sum_k c_k (a*b)_k."""
    return {(i, n + j, 2 * n + k) for i in range(n) for j in range(n) for k in range(n)
            if (B[1 << i][1 << j] >> k) & 1}


def zero_divisors(B):
    return [(x, y) for x in range(1, len(B)) for y in range(x, len(B)) if B[x][y] == 0]


def karatsuba_ccz(cols, n):
    """CCZ gates (u, v, w) of the recursion of Theorems 1 and 2 of arXiv:2501.16136 (Theorems 7 and 8 of
    arXiv:2407.08695 v1), on 3n qubits, with c'_i = sum_k Q[k][i] c_k (c' = Q^T c) and Q given by cols."""
    out = []

    def rec(a, b, c, cp):
        if len(a) == 1:
            if a[0] and b[0] and c[0]:
                out.append((a[0], b[0], c[0]))
            return
        if len(a) % 2:                                    # Theorem 2: pad to even length
            a, b, c, cp = a + [0], b + [0], c + [cp[0]], cp[1:] + [0, 0]
        h = len(a) // 2
        aL, aR, bL, bR, cL, cR, pL, pR = a[:h], a[h:], b[:h], b[h:], c[:h], c[h:], cp[:h], cp[h:]
        xor = lambda s, t: [u ^ v for u, v in zip(s, t)]
        rec(xor(aL, aR), xor(bL, bR), cR, pL)            # Theorem 1, three half-size products
        rec(aR, bR, xor(pL, cR), xor(pL, pR))
        rec(aL, bL, xor(cL, cR), xor(pL, cR))

    cprime = [sum(1 << (2 * n + k) for k in range(n) if (col >> k) & 1) for col in cols] + [0]
    a, b, c = ([1 << (r * n + i) for i in range(n)] for r in range(3))
    rec(a, b, c, cprime)
    return out


def generator_gates(poly):
    """Gate list of the published generator, transcribed by hand from src/gf_mult.rs (commit f00ef15) of
    github.com/VivienVandaele/quantum-binary-field-multiplier-synthesis. 4n qubits: a, b, c, n ancillas d."""
    n = poly.bit_length() - 1
    p = [(poly >> i) & 1 for i in range(n)]
    off = 3 * n
    red = [("cx", off + j - n + i, off + i) for i in range(1, n - 1) for j in range(n - i, n) if p[j]]
    red += [("cx", off + i + j, off + i) for i in range(n - 2, -1, -1) for j in range(1, n - i) if p[j]]
    g = []

    def push(*gate):
        if None not in gate[1:]:
            g.append(gate)

    def rec(a, b, c, d):
        a, b, c, d = list(a), list(b), list(c), list(d)
        if len(a) == 1:
            push("ccz", a[0], b[0], c[0])
            return
        if len(a) % 2:
            a, b, c, d = a + [None], b + [None], c + [d[0]], d[1:] + [None, None]
        h = len(a) // 2
        al, ar, bl, br, cl, cr, dl, dr = a[:h], a[h:], b[:h], b[h:], c[:h], c[h:], d[:h], d[h:]
        for i in range(h):
            push("cx", ar[i], al[i])
            push("cx", br[i], bl[i])
        rec(al, bl, cr, dl)
        for i in range(h):
            push("cx", br[i], bl[i])
            push("cx", ar[i], al[i])
        for i in range(h):
            push("cx", cr[i], cl[i])
            push("cx", dl[i], cr[i])
            push("cx", dr[i], dl[i])
        rec(ar, br, cr, dl)
        rec(al, bl, cl, cr)
        for i in range(h):
            push("cx", dr[i], dl[i])
            push("cx", dl[i], cr[i])
            push("cx", cr[i], cl[i])

    g += [("h", q) for q in range(2 * n, 3 * n)] + [("cx", q, q + n) for q in range(2 * n, 3 * n)] + red[::-1]
    rec(range(n), range(n, 2 * n), range(2 * n, 3 * n), range(3 * n, 4 * n))
    g += red + [("cx", q, q + n) for q in range(3 * n - 1, 2 * n - 1, -1)]
    g += [("h", q) for q in range(2 * n, 3 * n)]
    return g


def ccz_forms(gates, nq):
    """CCZ gates as linear forms, tracked through the CNOT gates; also whether the CNOT network is undone."""
    wires = [1 << q for q in range(nq)]
    out = []
    for gate in gates:
        if gate[0] == "cx":
            wires[gate[2]] ^= wires[gate[1]]
        elif gate[0] == "ccz":
            out.append(tuple(wires[q] for q in gate[1:]))
    return out, all(wires[q] == 1 << q for q in range(nq))


def karatsuba_gates(cczs, n):
    """3n qubits: Hadamards on c, the CCZ gates on their linear forms (one diagonal gate), Hadamards."""
    h = [("h", q) for q in range(2 * n, 3 * n)]
    return h + [("ccz-forms", cczs)] + h


def simulate(gates, nq, inputs):
    """State-vector simulation; column k of the result is the output state for basis input inputs[k]."""
    dim = 1 << nq
    st = np.zeros((dim, len(inputs)), dtype=complex)
    st[inputs, np.arange(len(inputs))] = 1
    idx = np.arange(dim)
    for gate in gates:
        if gate[0] == "h":
            lo = idx[((idx >> gate[1]) & 1) == 0]
            hi = lo | (1 << gate[1])
            a, b = st[lo].copy(), st[hi].copy()
            st[lo], st[hi] = (a + b) / np.sqrt(2), (a - b) / np.sqrt(2)
        elif gate[0] == "cx":
            st = st[idx ^ (((idx >> gate[1]) & 1) << gate[2])]
        elif gate[0] == "ccz-forms":
            par = lambda f: np.bitwise_count(idx & f).astype(np.int64) & 1
            phase = sum(par(u) & par(v) & par(w) for u, v, w in gate[1]) & 1
            st = st * (1 - 2 * phase)[:, None]
        else:
            x, y, z = gate[1:]
            st = st * (1 - 2 * ((idx >> x) & (idx >> y) & (idx >> z) & 1))[:, None]
    return st


def is_multiplier(gates, nq, n, B):
    """|a, b, c, 0> -> |a, b, c + ab, 0> exactly, for all 2^(3n) inputs."""
    inputs = np.arange(1 << (3 * n))
    st = simulate(gates, nq, inputs)
    mask = (1 << n) - 1
    want = [x ^ (B[x & mask][(x >> n) & mask] << (2 * n)) for x in inputs]
    return bool(np.allclose(st[want, np.arange(len(inputs))], 1, atol=1e-9))


def parity_table(cczs):
    """The T gates: parities with an odd coefficient in the sum of 4uvw = u+v+w-(u^v)-(u^w)-(v^w)+(u^v^w)."""
    coef = {}
    for u, v, w in cczs:
        for s, m in ((1, u), (1, v), (1, w), (-1, u ^ v), (-1, u ^ w), (-1, v ^ w), (1, u ^ v ^ w)):
            coef[m] = (coef.get(m, 0) + s) % 8
    return sorted(m for m, c in coef.items() if m and c % 2)


def merged_ccz(cczs):
    """CCZ count after merging gates with the same two control forms."""
    pairs = {}
    for u, v, w in cczs:
        key = (min(u, v), max(u, v))
        pairs[key] = pairs.get(key, 0) ^ w
    return sum(1 for w in pairs.values() if w)


def restrict(P, keep):
    """Set the qubits outside the mask keep to 0 (clean ancillas); equal parities cancel in pairs."""
    odd = set()
    for col in P:
        odd ^= {col & keep} - {0}
    return sorted(odd)


def signature(P, nv):
    """|P_al & P_be & P_ga| mod 2 for all al <= be <= ga (P_v = set of columns that contain qubit v)."""
    rows = [sum(((col >> v) & 1) << j for j, col in enumerate(P)) for v in range(nv)]
    return {t: popcount(rows[t[0]] & rows[t[1]] & rows[t[2]]) & 1
            for t in itertools.combinations_with_replacement(range(nv), 3)}


def target(mons, nv):
    return {t: int(t in mons) for t in itertools.combinations_with_replacement(range(nv), 3)}


def equal_up_to_clifford(P, mons, nv):
    """Second, direct test on all 2^nv inputs: sum_j [x.P_j] - 4 C(x) (mod 8) must be 2 g(x), where g has only
    linear terms and even quadratic terms over Z_4 (so it is made of S, Z and CZ gates)."""
    size = 1 << nv
    g = []
    for x in range(size):
        cub = sum(1 for i, j, k in mons if (x >> i) & (x >> j) & (x >> k) & 1) & 1
        d = (sum(popcount(x & col) & 1 for col in P) - 4 * cub) % 8
        if d % 2:
            return False
        g.append(d // 2)
    for v in range(nv):                                    # multilinear coefficients over Z_4
        for x in range(size):
            if (x >> v) & 1:
                g[x] = (g[x] - g[x ^ (1 << v)]) % 4
    return all(g[s] == 0 or (popcount(s) == 1) or (popcount(s) == 2 and g[s] % 2 == 0) for s in range(size))
