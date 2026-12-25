"""Puts the package root on sys.path and provides the planted GF(8) solutions."""
import os
import sys
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


@pytest.fixture(scope='session')
def planted():
    """The ten AlphaTensor-Quantum 29-term decompositions (in our basis) and ours, as sorted lists of ints."""
    from tcount.atq import gf8_decompositions
    from tcount.field import read_cols
    npz = os.path.join(ROOT, 'external', 'alphatensor_quantum', 'multiplication_finite_fields_no_gadgets.npz')
    _, sols = gf8_decompositions(npz)
    return sols + [sorted(read_cols(os.path.join(ROOT, 'data', 'gf8_T29.txt')))]
