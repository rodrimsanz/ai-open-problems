"""Claim (Section 2 table): no Waring decomposition of barenco_toff_4 of size 19..22 and none of nc_toff_5 of
size 21..24 (DRAT-certified); with the LP bounds 19 / 21 (11_benchmarks_lp.py) and the published 23 / 25 this
gives tau = 23 and 25. Columns in strict lex order, column 0 may be zero, so instance r covers sizes r-1, r.
Proof SHA-256 values are compared with data/benchmarks_drat_hashes.txt; positive controls r=24 / r=26 must be
SAT.
The encoding is tcount.encode.encode_tensor (no symmetry breaking).
usage: python scripts/12_benchmarks_sat.py [--no-control]"""
import os, sys, tempfile
import numpy as np
from _path import EXT, DATA
from tcount.field import reduce_factors, tensor_of
from tcount.drat import solve_certified
from tcount.encode import encode_tensor as encode
if __name__ == '__main__':
    d = np.load(os.path.join(EXT, 'alphatensor_quantum', 'benchmarks_no_gadgets.npz'))
    lines = open(os.path.join(DATA, 'benchmarks_drat_hashes.txt')).read().split('\n')
    ref = {line.split()[1]: line.split()[0] for line in lines if line.strip()}
    W = os.environ.get('WORKDIR', tempfile.gettempdir()); ok = True
    for name, rs, ctrl in (('barenco_toff_4', (22, 20), 24), ('nc_toff_5', (24, 22), 26)):
        S = tensor_of(reduce_factors(d[name][0]))
        for r in rs:
            nv, cls, Y = encode(S, r)
            rec = solve_certified(nv, cls, os.path.join(W, f'{name}_r{r}'))
            same = rec.get('proof_sha256') == ref.get(f'{name}_r{r}.drat')
            print(f'{name} r={r} (sizes {r-1},{r}): {rec["result"]} solve {rec["solve_s"]}s | '
                  f'proof hash identical to published: {same}', flush=True)
            ok &= rec['result'] == 'UNSAT-VERIFIED'
        if '--no-control' not in sys.argv:
            nv, cls, Y = encode(S, ctrl)
            rec = solve_certified(nv, cls, os.path.join(W, f'{name}_r{ctrl}'))
            good = False
            if rec['result'] == 'SAT':
                mdl = set(x for x in rec['model'] if x > 0)
                cols = [[int(Y[a][j] in mdl) for a in range(S.shape[0])] for j in range(ctrl)]
                good = np.array_equal(tensor_of(reduce_factors(cols)), S)
            print(f'{name} positive control r={ctrl}: {rec["result"]}, '
                  f'solution reproduces the tensor: {good}', flush=True)
            ok &= good
    print('ALL OK' if ok else 'FAILED')
