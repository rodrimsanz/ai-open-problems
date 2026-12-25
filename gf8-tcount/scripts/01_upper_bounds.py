"""Claim: the 17-, 29- and 39-term decompositions for GF(4), GF(8), GF(16) are valid (Sections 2-3).
Checks eq. (1) mod 2 and the exact Z_8 phase function on all 2^{3m} inputs; also the code of Theorem 1."""
import os
from _path import DATA
from tcount.field import cubic, sig_ok, phase_check, code_weights, code_dim, read_cols
ok_all = True
for m, fn in [(2, 'gf4_T17.txt'), (3, 'gf8_T29.txt'), (4, 'gf16_T39.txt')]:
    cols = read_cols(os.path.join(DATA, fn)); n = 3 * m; T = cubic(m)
    a = sig_ok(n, T, cols); b = phase_check(n, T, cols)
    ws = code_weights(n, cols); dim = code_dim(n, cols)
    c = dim == n and all(w % 2 == 0 for w in ws) and min(ws) >= 2 * m + 2
    print(f'm={m} {fn}: {len(cols)} distinct={len(set(cols))==len(cols)} | eq.(1) mod 2: {a} | exact Z8 phase: {b} | '
          f'code dim {dim}, weights even, min {min(ws)} >= {2*m+2}: {c}')
    ok_all &= a and b and c and len(set(cols)) == len(cols) and 0 not in cols
print('ALL OK' if ok_all else 'FAILED')
