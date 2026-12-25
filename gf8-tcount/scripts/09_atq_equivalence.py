"""Claim (Section 3, upper bound): the AlphaTensor-Quantum GF(8) tensor equals ours after a change of basis
A in GL_9(F2), and all ten published 29-term decompositions map to valid decompositions of our tensor.
A is found by a SAT solver (tcount.atq); then everything is checked directly (eq. (1), exact Z_8 phase)."""
import os
import numpy as np
from _path import EXT
from tcount.atq import gf8_decompositions
from tcount.field import cubic, dense, sig_ok, phase_check, rank2, row_ints, reduce_factors, tensor_of

npz = os.path.join(EXT, 'alphatensor_quantum', 'multiplication_finite_fields_no_gadgets.npz')
A, sols = gf8_decompositions(npz)
S_ours = dense(9, cubic(3))
S_theirs = tensor_of(reduce_factors(np.load(npz)['gf_2pow3_mult_comp2'][0]))
same = np.array_equal(np.einsum('abc,ai,bj,ck->ijk', S_ours, A, A, A) % 2, S_theirs)
print('A found and invertible:', rank2(row_ints(A)) == 9)
print('A^T-transformed tensor equals the AlphaTensor-Quantum tensor:', same)
ok = same
for k, cols in enumerate(sols):
    valid = len(cols) == len(set(cols)) == 29 and sig_ok(9, cubic(3), cols) and phase_check(9, cubic(3), cols)
    print(f'  decomposition {k}: {len(set(cols))} distinct factors, valid for our GF(8) tensor: {valid}')
    ok &= valid
print('all ten valid:', ok and len(sols) == 10)
print('ALL OK' if ok and len(sols) == 10 else 'FAILED')
