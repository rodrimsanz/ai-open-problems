"""The tensor and the exact checks of decompositions."""
import itertools
import os
import random
import numpy as np
from helpers import DATA
from tcount.field import cubic, dense, entry, sig_ok, phase_check, read_cols, slice_ranks, tensor_of, gfmul

FILES = [(2, 'gf4_T17.txt', 17), (3, 'gf8_T29.txt', 29), (4, 'gf16_T39.txt', 39)]


def test_field_multiplication():
    for m in (2, 3, 4):
        q = 1 << m
        for x in range(1, q):
            assert any(gfmul(x, y, m) == 1 for y in range(1, q))
        for x, y, z in itertools.product(range(q), repeat=3):
            assert gfmul(gfmul(x, y, m), z, m) == gfmul(x, gfmul(y, z, m), m)
            assert gfmul(x, y ^ z, m) == gfmul(x, y, m) ^ gfmul(x, z, m)


def test_tensor_is_symmetric_with_zero_diagonal():
    for m in (2, 3):
        n = 3 * m
        S = dense(n, cubic(m))
        for a, b, c in itertools.product(range(n), repeat=3):
            assert S[a, b, c] == entry(cubic(m), a, b, c) == S[b, c, a] == S[b, a, c]
            if len({a, b, c}) < 3:
                assert S[a, b, c] == 0


def test_known_decompositions():
    for m, fn, size in FILES:
        cols = read_cols(os.path.join(DATA, fn))
        assert len(cols) == len(set(cols)) == size and 0 not in cols
        assert sig_ok(3 * m, cubic(m), cols) and phase_check(3 * m, cubic(m), cols)


def test_broken_decompositions_fail():
    rng = random.Random(1)
    cols = read_cols(os.path.join(DATA, 'gf8_T29.txt'))
    T = cubic(3)
    for _ in range(20):
        bad = cols[:]
        bad[rng.randrange(29)] ^= 1 << rng.randrange(9)
        assert not sig_ok(9, T, bad) and not phase_check(9, T, bad)
    assert not sig_ok(9, T, cols[1:]) and not phase_check(9, T, cols[1:])


def test_sig_ok_agrees_with_tensor():
    rng = random.Random(2)
    S = dense(6, cubic(2))
    for _ in range(300):
        cols = rng.sample(range(1, 64), rng.randrange(1, 20))
        Y = np.array([[(y >> a) & 1 for a in range(6)] for y in cols])
        assert sig_ok(6, cubic(2), cols) == np.array_equal(tensor_of(Y), S)
    cols = read_cols(os.path.join(DATA, 'gf4_T17.txt'))
    assert sig_ok(6, cubic(2), cols)


def test_slice_ranks():
    assert slice_ranks(2) == {4: 63}
    assert slice_ranks(3) == {6: 511}
