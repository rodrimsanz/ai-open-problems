"""Independent check of the 17-, 29- and 39-term decompositions for GF(4), GF(8) and GF(16).

For each field we build the multiplication tensor from the field arithmetic and check
  (1) the tensor identity  sum_y y (x) y (x) y = S  (mod 2), all index triples, repeated ones included;
  (2) the phase identity   sum_y (y.x mod 2) = 4 C(x) + (Clifford phase)  (mod 8)  on every input x.
For GF(8) we also simulate the circuit (CNOT + T + diagonal Clifford) as a 512 x 512 unitary and compare it
with the CCZ circuit of the cubic C and with the multiplier |a, b, c> -> |a, b, c + ab>.

Data convention: the integer y is a vector of F_2^(3m), bit v = variable v. Variables 0..m-1 are a,
m..2m-1 are b, 2m..3m-1 are c. A field element is a polynomial in x, bit i = coefficient of x^i.
"""
import itertools
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
POLY = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011}  # x^2+x+1, x^3+x+1, x^4+x+1, ...
FILES = {2: "gf4_T17.txt", 3: "gf8_T29.txt", 4: "gf16_T39.txt"}


def gf_mul(a, b, m, poly=None):
    """Product in GF(2^m): carry-less product, then reduction modulo the field polynomial."""
    poly = POLY[m] if poly is None else poly
    r = 0
    for i in range(m):
        if b >> i & 1:
            r ^= a << i
    for i in range(2 * m - 2, m - 1, -1):
        if r >> i & 1:
            r ^= poly << (i - m)
    return r


def monomials(m, poly=None):
    """Monomials a_i b_j c_k of the cubic C(a, b, c) = sum_k c_k (ab)_k, as triples of variable indices."""
    return [(i, m + j, 2 * m + k) for i, j, k in itertools.product(range(m), repeat=3)
            if gf_mul(1 << i, 1 << j, m, poly) >> k & 1]


def signature_tensor(m, poly=None):
    """Symmetric 0/1 tensor: S[u, v, w] = 1 iff x_u x_v x_w is a monomial of C (0 on repeated indices)."""
    S = np.zeros((3 * m,) * 3, dtype=np.int64)
    for mono in monomials(m, poly):
        for p in itertools.permutations(mono):
            S[p] = 1
    return S


def bits(values, n):
    """0/1 matrix whose row r holds the n bits of values[r]."""
    return (np.asarray(values, dtype=np.int64)[:, None] >> np.arange(n)) & 1


def load(m):
    """Decomposition from data/ as a list of integers (the GF(4) file starts with the number of terms)."""
    values = [int(v) for v in (DATA / FILES[m]).read_text().split()]
    return values[1:] if values[0] == len(values) - 1 else values


def tensor_identity(Y, m):
    B = bits(Y, 3 * m)
    return np.array_equal(np.einsum("ta,tb,tc->abc", B, B, B) % 2, signature_tensor(m))


def clifford_coefficients(Y, m):
    """Moebius coefficients c[s] of g(x) = sum_y (y.x mod 2) - 4 C(x) mod 8, so g(x) = sum_{s in x} c[s]."""
    n = 3 * m
    x = np.arange(2 ** n)
    f = sum(np.bitwise_count(x & y) % 2 for y in Y)          # how many T gates add a phase on input x
    X = bits(x, n)
    C = sum(X[:, u] * X[:, v] * X[:, w] for u, v, w in monomials(m)) % 2
    c = (f - 4 * C) % 8
    for v in range(n):
        hi = x[(x >> v) & 1 == 1]
        c[hi] -= c[hi ^ (1 << v)]
    return c % 8


def is_diagonal_clifford(c):
    """exp(i pi g/4) is a diagonal Clifford (S, CZ) iff c = 0 on |s| = 0 and |s| >= 3, c is even on |s| = 1
    and 0 mod 4 on |s| = 2."""
    deg = np.bitwise_count(np.arange(len(c)))
    return bool((c[deg == 0] == 0).all() and (c[deg == 1] % 2 == 0).all()
                and (c[deg == 2] % 4 == 0).all() and (c[deg >= 3] == 0).all())


def t_circuit(Y, c, n):
    """CNOT + T circuit for the parities in Y, followed by the diagonal Clifford that cancels g."""
    gates = []
    for y in Y:
        support = [v for v in range(n) if y >> v & 1]
        ladder = [("cx", v, support[0]) for v in support[1:]]
        gates += ladder + [("t", support[0])] + ladder[::-1]
    for s in range(1, 2 ** n):
        q = [v for v in range(n) if s >> v & 1]
        if len(q) == 1 and c[s]:
            gates.append(("s", q[0], (-c[s] // 2) % 4))          # S^k = exp(i pi k x_q / 2)
        if len(q) == 2 and c[s]:
            gates.append(("cz", *q))
    return gates


def simulate(gates, n, U=None):
    """Apply a gate list to the matrix U (rows are basis states, bit v of the index = qubit v)."""
    x = np.arange(2 ** n)
    U = np.eye(2 ** n, dtype=complex) if U is None else U
    bit = lambda v: (x >> v) & 1
    for name, *q in gates:
        if name == "cx":
            U = U[x ^ (bit(q[0]) << q[1])]
        elif name == "h":
            U = (U[x & ~(1 << q[0])] + (1 - 2 * bit(q[0]))[:, None] * U[x | (1 << q[0])]) / np.sqrt(2)
        else:
            if name == "t":
                angle = np.pi / 4 * bit(q[0])
            elif name == "s":
                angle = np.pi / 2 * q[1] * bit(q[0])
            elif name == "cz":
                angle = np.pi * bit(q[0]) * bit(q[1])
            elif name == "ccz":
                angle = np.pi * bit(q[0]) * bit(q[1]) * bit(q[2])
            U = np.exp(1j * angle)[:, None] * U
    return U


def multiplier(m):
    """Permutation matrix of |a, b, c> -> |a, b, c + ab> built from gf_mul."""
    N = 2 ** (3 * m)
    P = np.zeros((N, N))
    for a, b, c in itertools.product(range(2 ** m), repeat=3):
        P[a | b << m | (c ^ gf_mul(a, b, m)) << 2 * m, a | b << m | c << 2 * m] = 1
    return P


def main():
    ok = True
    print(" m  terms  distinct  tensor identity  phase identity (mod 8)  Clifford correction")
    for m in (2, 3, 4):
        Y = load(m)
        c = clifford_coefficients(Y, m)
        deg = np.bitwise_count(np.arange(len(c)))
        good = [len(set(Y)) == len(Y) and 0 not in Y, tensor_identity(Y, m), is_diagonal_clifford(c)]
        ok &= all(good)
        print(f"{m:2d}  {len(Y):5d}  {str(good[0]):8s}  {str(good[1]):15s}  {str(good[2]):22s}  "
              f"{np.count_nonzero(c[deg == 1])} S-type, {np.count_nonzero(c[deg == 2])} CZ")
    m, n, Y = 3, 9, load(3)
    gates = t_circuit(Y, clifford_coefficients(Y, 3), n)
    U_t = simulate(gates, n)
    U_ccz = simulate([("ccz", *mono) for mono in monomials(m)], n)
    hadamards = [("h", 2 * m + k) for k in range(m)]
    U_mult = simulate(hadamards, n, simulate(gates, n, simulate(hadamards, n)))
    count = {g: sum(1 for gate in gates if gate[0] == g) for g in ("t", "cx", "s", "cz")}
    err_ccz, err_mult = np.abs(U_t - U_ccz).max(), np.abs(U_mult - multiplier(m)).max()
    ok &= count["t"] == 29 and err_ccz < 1e-9 and err_mult < 1e-9
    print(f"\nGF(8) circuit: {count['t']} T, {count['cx']} CNOT, {count['s']} S-type, {count['cz']} CZ, "
          f"{len(monomials(m))} CCZ in the reference circuit")
    print(f"max |U_T - U_CCZ| = {err_ccz:.1e}    max |H U_T H - multiplier| = {err_mult:.1e}")
    print("ALL OK" if ok else "FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
