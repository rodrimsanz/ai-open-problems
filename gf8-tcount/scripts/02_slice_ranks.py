"""Claim (Proposition 2, numerical sanity check): rank S_z = 2m for every z != 0, here for m = 2..5."""
import sys
from _path import ROOT
from tcount.field import slice_ranks
ok = True
for m in range(2, 6 if len(sys.argv) < 2 else int(sys.argv[1]) + 1):
    H = slice_ranks(m); good = H == {2 * m: 2 ** (3 * m) - 1}; ok &= good
    print(f'm={m}: {H}  -> all equal 2m: {good}', flush=True)
print('ALL OK' if ok else 'FAILED')
