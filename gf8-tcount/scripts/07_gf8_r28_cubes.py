"""Claim (Section 3, certified run): no decomposition of size 27 or 28 in symmetry cases 0-3 (r = 28).

Cube-and-conquer with tcount.cubes.kids. The run starts from the depth-2 cubes (680 per case). CaDiCaL solves
each cube and writes a DRAT proof, and drat-trim checks it. A cube of depth 2 or 3 that is still running after
TL seconds is stopped and split one row deeper; depth-4 cubes run without a limit. The log is JSONL and the
run can be resumed.

The published log data/gf8_r28_cubes.jsonl.gz has 277 139 verified leaves and 129 split cubes, and
08_gf8_r28_coverage.py checks that it covers the whole tree. The proofs were not stored: the log only records
that each proof was checked. This script re-proves a random sample of the published leaves, or the whole run.

Cost of the whole run on one core, about 60 CPU-hours: the log has 14.5 h of solver time for the leaves and
21.5 h for the 129 runs stopped at 600 s; checking a proof takes about as long as finding it (scripts/06), and
writing the files adds about 0.1 s per leaf (measured with sample).

  python scripts/07_gf8_r28_cubes.py sample K [SEED]       re-prove K random published leaves (< 1 s each)
  python scripts/07_gf8_r28_cubes.py run [TL] [LOG] [NW]   full re-run (defaults: 600, r28.jsonl, 4 workers)
"""
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from collections import Counter
from multiprocessing import Pool
from _path import DATA
from tcount import cubes as C
from tcount.drat import solve_certified
from tcount.encode import encode

r = 28
CASES = [0, 1, 2, 3]
W = os.environ.get('WORKDIR', tempfile.gettempdir())


def leaf(case, fixed):
    """Solve one cube with a checked proof; return its result and solver time."""
    nv, cls = encode(case, r, [tuple(x) for x in fixed])
    d = solve_certified(nv, cls, os.path.join(W, C.cid(case, r, fixed)), check_timeout=20000)
    return dict(res=d['result'], t=d['solve_s'])


def work(job):
    """One job of the run: depth-4 cubes in this process, shallower ones in a subprocess with a time limit."""
    case, fixed, TL = job
    if len(fixed) >= 4:
        d = leaf(case, fixed)
    else:
        t = time.time()
        try:
            o = subprocess.run([sys.executable, __file__, 'leaf', str(case), json.dumps(fixed)],
                               capture_output=True, text=True, timeout=TL)
            d = json.loads(o.stdout.strip().splitlines()[-1])
        except subprocess.TimeoutExpired:
            d = dict(res='TIMEOUT', t=round(time.time() - t, 1))
    d.update(id=C.cid(case, r, fixed), case=case, depth=len(fixed))
    if d['res'] == 'SAT':
        d['fixed'] = fixed
    return d


def sample(K, seed):
    """Re-prove K random leaves of the published tree."""
    log = gzip.open(os.path.join(DATA, 'gf8_r28_cubes.jsonl.gz'), 'rt')
    status = {d['id']: d['res'] for d in map(json.loads, log)}
    leaves = [(case, f) for case, f, s in C.walk(r, CASES, status) if s == 'UNSAT-VERIFIED']
    print(f'{len(leaves)} published leaves; re-proving {K} of them (seed {seed})', flush=True)
    ok = True
    wall = 0.0
    for case, f in random.Random(seed).sample(leaves, K):
        t = time.time()
        d = leaf(case, f)
        wall += time.time() - t
        ok &= d['res'] == 'UNSAT-VERIFIED'
        print(f'case {case} depth {len(f)} {C.cid(case, r, f)}: {d["res"]}, solver {d["t"]} s, '
              f'total {time.time() - t:.1f} s', flush=True)
    print(f'mean time per leaf (encode, solve, proof check): {wall / K:.2f} s')
    print('ALL OK' if ok else 'FAILED')


def run(TL, LOG, NW):
    """The whole cube-and-conquer run, resumable from LOG."""
    done = {}
    if os.path.exists(LOG):
        for line in open(LOG):
            try:
                d = json.loads(line)
                done[d['id']] = d['res']
            except ValueError:
                pass
    frontier = [(case, f2) for case in CASES for f1 in C.kids(r, []) for f2 in C.kids(r, f1)]
    with open(LOG, 'a') as log, Pool(NW) as P:
        while frontier:
            todo = [(c, f, TL) for c, f in frontier if C.cid(c, r, f) not in done]
            for d in P.imap_unordered(work, todo):
                done[d['id']] = d['res']
                log.write(json.dumps(d) + '\n')
                log.flush()
                if d['res'] == 'SAT':
                    print('SAT FOUND', d, flush=True)
            frontier = [(c, ch) for c, f in frontier if done[C.cid(c, r, f)] == 'TIMEOUT'
                        for ch in C.kids(r, f)]
            print('level done; next frontier', len(frontier), flush=True)
    print('FINAL', Counter(done.values()))


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'sample'
    if mode == 'leaf':
        print(json.dumps(leaf(int(sys.argv[2]), json.loads(sys.argv[3]))))
    elif mode == 'sample':
        sample(int(sys.argv[2]) if len(sys.argv) > 2 else 20, int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    else:
        args = sys.argv[2:] + [None] * 3
        run(float(args[0] or 600), args[1] or 'r28.jsonl', int(args[2] or 4))
