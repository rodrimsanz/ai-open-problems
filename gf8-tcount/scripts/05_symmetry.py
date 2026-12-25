"""Claim (Section 3): the symmetry group G has order 882, acts linearly, preserves the GF(8) tensor, and has five
orbits on F2^9 \\ {0} of sizes 21, 49, 147, 147, 147."""
import os
import numpy as np
from _path import DATA
from tcount.field import cubic, dense, sig_ok, read_cols
from tcount.group import G, ORBS, generators
N = 9; T = cubic(3); S = dense(N, T)
gens_ok = all(np.linalg.matrix_rank(A.astype(float)) == N and
              np.array_equal(np.einsum('abc,ai,bj,ck->ijk', S, A.astype(np.int64), A.astype(np.int64), A.astype(np.int64)) % 2, S)
              for A in generators().values())
lin = all(g[x ^ y] == g[x] ^ g[y] for g in G for x in range(1, 512) for y in (1, 2, 4, 8, 16, 32, 64, 128, 256))
sol = read_cols(os.path.join(DATA, 'gf8_T29.txt'))
maps = all(sig_ok(N, T, [g[y] for y in sol]) for g in G)
sizes = [len(o) for o in ORBS]
part = sorted(y for o in ORBS for y in o) == list(range(1, 512))
print('generators invertible and preserve S exactly:', gens_ok)
print('group order', len(G), '| all elements linear:', lin, '| map the 29-term solution to solutions:', maps)
print('orbit sizes', sizes, 'representatives', [o[0] for o in ORBS], '| partition of F2^9\\{0}:', part)
print('ALL OK' if gens_ok and lin and maps and len(G) == 882 and sizes == [21, 49, 147, 147, 147] and part else 'FAILED')
