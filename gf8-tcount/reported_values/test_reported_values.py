import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from circuits import (ccz_forms, cubic_monomials, equal_up_to_clifford, generator_gates, is_multiplier,
                      karatsuba_ccz, karatsuba_gates, merged_ccz, parity_table, product_table,
                      reduction_columns, restrict, signature, target, zero_divisors)
from fasttodd import fasttodd, move, simplify


def field(poly):
    n = poly.bit_length() - 1
    B = product_table(reduction_columns(poly), n)
    return n, B, cubic_monomials(B, n)


def test_inputs_are_multipliers():
    for poly in (0b1011, 0b1101):
        n, B, mons = field(poly)
        cz = karatsuba_ccz(reduction_columns(poly), n)
        assert (len(cz), merged_ccz(cz)) == (8, 6)
        assert is_multiplier(karatsuba_gates(cz, n), 3 * n, n, B)
        gates = generator_gates(poly)
        cz12, undone = ccz_forms(gates, 4 * n)
        assert undone and is_multiplier(gates, 4 * n, n, B)
        assert signature(restrict(parity_table(cz12), 511), 9) == target(mons, 9)


def test_fasttodd_keeps_the_tensor():
    n, B, mons = field(0b1011)
    P = parity_table(karatsuba_ccz(reduction_columns(0b1011), n))
    for seed in range(5):
        R = fasttodd(P, 9, seed)
        assert len(R) >= 29 and signature(R, 9) == target(mons, 9) and equal_up_to_clifford(R, mons, 9)


def test_gf4_row_of_table_3():
    n, B, mons = field(0b111)
    R = fasttodd(parity_table(karatsuba_ccz(reduction_columns(0b111), n)), 6, 0)
    assert len(R) == 17 and signature(R, 6) == target(mons, 6)


def test_the_two_checks_agree_on_random_moves():
    rng = random.Random(1)
    n, B, mons = field(0b1011)
    P = parity_table(karatsuba_ccz(reduction_columns(0b1011), n))
    for _ in range(20):
        Q = move(P, rng.randrange(1, 512), rng.randrange(1, 1 << len(P)))
        assert (signature(Q, 9) == target(mons, 9)) == equal_up_to_clifford(Q, mons, 9)
    assert simplify([3, 3, 5, 0]) == [5]


def test_wrong_reduction_has_zero_divisors():
    B = product_table([0b001, 0b011], 3)                   # x^3 -> 1, x^4 -> 1 + x
    assert zero_divisors(B)
