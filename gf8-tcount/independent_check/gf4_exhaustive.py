"""GF(4): list every solution of the tensor identity and find the smallest one (exhaustive: tau = 17).

A decomposition is a set Y of nonzero vectors of F_2^6 (a vector used twice can be dropped: two T gates on
the same parity are an S gate). Its indicator vector u in F_2^63 must solve the linear system
    sum over y with y_a y_b y_c = 1 of u_y = S[a, b, c]  (mod 2)   for all a <= b <= c.
The solutions form a coset u_0 + K of a linear code K. We list all elements of the coset and count weights.
"""
import itertools

import numpy as np

from check_upper_bounds import clifford_coefficients, is_diagonal_clifford, load, signature_tensor


def solve_mod2(rows, n):
    """Solve a linear system over F_2, rows = [(mask of variables, rhs)]. Returns (solution, kernel basis)."""
    pivots = {}                                    # pivot variable -> (row mask, rhs), fully reduced
    for mask, rhs in rows:
        for p, (pm, pr) in pivots.items():
            if mask >> p & 1:
                mask, rhs = mask ^ pm, rhs ^ pr
        if mask == 0:
            assert rhs == 0, "inconsistent system"
            continue
        p = mask.bit_length() - 1
        for q, (qm, qr) in list(pivots.items()):
            if qm >> p & 1:
                pivots[q] = (qm ^ mask, qr ^ rhs)
        pivots[p] = (mask, rhs)
    u0 = sum(1 << p for p, (_, r) in pivots.items() if r)
    free = [v for v in range(n) if v not in pivots]
    kernel = [(1 << f) | sum(1 << p for p, (pm, _) in pivots.items() if pm >> f & 1) for f in free]
    return u0, kernel


def coset_of_solutions():
    """All solutions of the GF(4) system as 63-bit indicator vectors, with their weights."""
    m, n = 2, 6
    S = signature_tensor(m)
    vectors = list(range(1, 2 ** n))               # bit i of u <-> vector vectors[i] = i + 1
    rows = []
    for a, b, c in itertools.combinations_with_replacement(range(n), 3):
        need = (1 << a) | (1 << b) | (1 << c)
        rows.append((sum(1 << i for i, y in enumerate(vectors) if y & need == need), int(S[a, b, c])))
    u0, kernel = solve_mod2(rows, len(vectors))
    coset = np.array([u0], dtype=np.uint64)
    for g in kernel:
        coset = np.concatenate([coset, coset ^ np.uint64(g)])
    return np.bitwise_count(coset), coset, len(rows), len(kernel)


def main():
    weights, coset, n_rows, n_kernel = coset_of_solutions()
    m, vectors = 2, list(range(1, 64))
    print(f"linear system: {n_rows} equations, {len(vectors)} unknowns, kernel dimension {n_kernel}")
    print(f"coset size {len(coset)} = 2^{n_kernel}; minimum weight {weights.min()}")
    values, counts = np.unique(weights, return_counts=True)
    sizes = ", ".join(f"{v} ({c})" for v, c in zip(values[:4], counts[:4]))
    print("  smallest sizes (number of solutions):", sizes)
    data = sum(1 << (y - 1) for y in load(2))
    best = [int(u) for u in coset[weights == weights.min()]]
    ok = weights.min() == 17 and data in best
    ok &= all(is_diagonal_clifford(clifford_coefficients([i + 1 for i in range(63) if u >> i & 1], m))
              for u in best)
    print("the 17-term decomposition of data/gf4_T17.txt is one of them; all minimum ones pass the phase "
          "identity:", ok)
    print("ALL OK" if ok else "FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
