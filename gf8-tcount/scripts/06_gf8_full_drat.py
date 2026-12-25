"""Claim (Section 3, certified re-run): no decomposition of the GF(8) tensor of size 21..26 (r = 22, 24, 26,
all five symmetry cases) and none of size 27..28 in case 4 (r = 28). Each instance is solved without cubes by
CaDiCaL 1.5.3 and its DRAT proof is checked by drat-trim. CNF and proof hashes are compared with
data/gf8_full_drat.jsonl.

usage: python scripts/06_gf8_full_drat.py [r:case ...]
Default: all 16 jobs, about 35 min on one core (published log). r = 26 cases 0-1 take about 12 min each and
need up to 1.6 GB of disk for the proof. Quick test: 22:3."""
import json, os, sys, tempfile
from _path import DATA
from tcount.encode import encode
from tcount.drat import solve_certified
ref = {(d['r'], d['case']): d for d in map(json.loads, open(os.path.join(DATA, 'gf8_full_drat.jsonl')))}
jobs = [tuple(map(int, a.split(':'))) for a in sys.argv[1:]] or sorted(ref)
W = os.environ.get('WORKDIR', tempfile.gettempdir())
ok_all = True
for r, case in jobs:
    nv, cls = encode(case, r)
    rec = solve_certified(nv, cls, os.path.join(W, f'gf8_r{r}_c{case}'))
    rec.update(r=r, case=case)
    same = rec['cnf_sha256'] == ref[(r, case)]['cnf_sha256']
    proof_same = rec.get('proof_sha256') == ref[(r, case)].get('proof_sha256')
    keys = ('r', 'case', 'result', 'solve_s', 'check_s', 'proof_MB')
    print(json.dumps({k: rec[k] for k in keys if k in rec}),
          '| CNF identical to published:', same, '| proof identical:', proof_same, flush=True)
    ok_all &= rec['result'] == 'UNSAT-VERIFIED' and same
print('ALL OK' if ok_all else 'FAILED')
