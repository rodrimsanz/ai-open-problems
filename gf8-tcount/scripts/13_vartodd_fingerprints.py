"""Claim (Section 4 and Table 1): slice-rank spectra {rank: #z} and zero divisors of the 9-qubit GF(8) benchmark
tensors. GF(8) (both irreducible polynomials), AlphaTensor-Quantum gf_2pow3_mult and VarTODD Khoruzhii gf2^3 give
{6: 511} and no zero divisors; VarTODD Vandaele gf2^3_320 / _310 give {4: 14, 6: 329, 8: 168} and have zero divisors,
e.g. x * (1 + x + x^2) = 0 for _320 (bit i of a register = coefficient of x^i). The spectrum is a GL_9 invariant."""
import os, itertools
import numpy as np
from _path import EXT
from tcount.field import cubic, dense, rank2, reduce_factors, tensor_of
def spectrum(S):
    n = S.shape[0]; H = {}
    for z in range(1, 1 << n):
        Sz = np.zeros((n, n), dtype=np.int64)
        for a in range(n):
            if z >> a & 1: Sz ^= S[a]
        r = rank2([int(''.join(map(str, row)), 2) for row in Sz]); H[r] = H.get(r, 0) + 1
    return dict(sorted(H.items()))
def split_beta(S, m=3):
    nz = np.argwhere(S)
    if not all(sorted([a // m, b // m, c // m]) == [0, 1, 2] for a, b, c in nz): return None
    B = S[:m, m:2 * m, 2 * m:]
    return lambda x, y: sum(1 << k for k in range(m) if sum(B[i, j, k] for i in range(m) for j in range(m) if x >> i & 1 and y >> j & 1) % 2)
def zero_divisors(S):
    beta = split_beta(S)
    if beta is None: return 'not split a|b|c'
    return [(x, y) for x in range(1, 8) for y in range(1, 8) if beta(x, y) == 0]
cases = [('GF(8), x^3+x+1', dense(9, cubic(3, 0b1011))), ('GF(8), x^3+x^2+1', dense(9, cubic(3, 0b1101)))]
d = np.load(os.path.join(EXT, 'alphatensor_quantum', 'multiplication_finite_fields_no_gadgets.npz'))
cases.append(('AlphaTensor-Quantum gf_2pow3_mult', tensor_of(reduce_factors(d['gf_2pow3_mult_comp2'][0]))))
for lab, fn in [('VarTODD Khoruzhii gf2^3', 'khoruzhii_gf2^3.npy'), ('VarTODD Vandaele gf2^3_320', 'vandaele_gf2^3_320.npy'),
                ('VarTODD Vandaele gf2^3_310', 'vandaele_gf2^3_310.npy')]:
    Y = np.load(os.path.join(EXT, 'VarTodd', fn)).astype(np.int64)
    if lab.endswith('320'): print(f'{lab}: {Y.shape[0]} columns (factors)')
    cases.append((lab, tensor_of(Y)))
field = {6: 511}; bad = {4: 14, 6: 329, 8: 168}; ok = True
for lab, S in cases:
    sp = spectrum(S); zd = zero_divisors(S)
    print(f'{lab}: slice ranks {sp}; zero divisor pairs (x,y), x*y=0: {zd if zd else "none"}', flush=True)
    if 'AlphaTensor' in lab:
        print('   (ATQ coordinates do not split the registers; 09_atq_equivalence.py maps this tensor onto GF(8) by an explicit A in GL_9)')
        ok &= sp == field
    else: ok &= (sp == bad and bool(zd)) if 'Vandaele' in lab else (sp == field and zd == [])
    if lab.endswith('320'): ok &= (0b010, 0b111) in zd; print('   x * (1+x+x^2) = 0:', (0b010, 0b111) in zd)
print('ALL OK' if ok else 'FAILED')
