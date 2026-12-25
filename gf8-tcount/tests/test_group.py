"""The symmetry group: every element is linear and maps decompositions to decompositions."""
import numpy as np
from tcount.field import cubic, dense, rank2, row_ints
from tcount.group import point_group, orbits, perm_matrix, G, ORBS


def act(B, S):
    """(B x B x B) S, i.e. sum_abc B_ia B_jb B_kc S_abc mod 2."""
    T = np.tensordot(B, S, axes=(1, 0))
    T = np.tensordot(B, T, axes=(1, 1)).transpose(1, 0, 2)
    T = np.tensordot(B, T, axes=(1, 2)).transpose(1, 2, 0)
    return T % 2


def check_group(m, order, sizes):
    n = 3 * m
    S = dense(n, cubic(m))
    grp = point_group(m)
    assert len(grp) == order
    P = np.array(grp)
    x = np.arange(1 << n)
    for i in range(n):
        assert np.array_equal(P[:, x ^ (1 << i)], P[:, x] ^ P[:, [1 << i]])       # linear
    for g in grp:
        B = perm_matrix(g, n)
        assert rank2(row_ints(B)) == n
        assert np.array_equal(act(B, S), S)          # so y -> B y maps decompositions to decompositions
    orbs = orbits(grp)
    assert [len(o) for o in orbs] == sizes
    assert sorted(y for o in orbs for y in o) == list(range(1, 1 << n))


def test_group_gf4():
    check_group(2, 108, [9, 9, 18, 27])


def test_group_gf8():
    check_group(3, 882, [21, 49, 147, 147, 147])
    assert len(G) == 882 and [o[0] for o in ORBS] == [1, 73, 9, 74, 75]


def test_act():
    S = dense(9, cubic(3))
    B = np.eye(9, dtype=np.int64)
    B[0, 3] = 1                                         # not a symmetry
    assert np.array_equal(act(B, S), np.einsum('ia,jb,kc,abc->ijk', B, B, B, S) % 2)
    assert not np.array_equal(act(B, S), S)
