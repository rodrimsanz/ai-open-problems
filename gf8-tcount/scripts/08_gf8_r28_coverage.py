"""Claim: the r = 28 cube tree of cases 0-3 has no missing leaf.

Walk the tree from the empty cube with tcount.cubes.kids. Every cube of depth >= 2 must be UNSAT-VERIFIED in
the log (a proved leaf) or TIMEOUT with all its children covered. Also checked: the log has no SAT record,
every record of the log is a node of this tree (so the log belongs to this tree), no two nodes share an id.
Not checked here: that the proofs behind the log records were correct (see 07_gf8_r28_cubes.py sample).

usage: python scripts/08_gf8_r28_coverage.py [log.jsonl or .jsonl.gz]   (default: data/gf8_r28_cubes.jsonl.gz)
"""
import gzip
import json
import os
import sys
from _path import DATA
from tcount.cubes import coverage

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(DATA, 'gf8_r28_cubes.jsonl.gz')
records = [json.loads(line) for line in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path))]
status = {d['id']: d['res'] for d in records}
counts, missing, used = coverage(28, [0, 1, 2, 3], status)
n_sat = sum(d['res'] == 'SAT' for d in records)
orphans = set(status) - set(used)
print(f'r=28 cases 0-3: {counts["leaf"]} proved leaves, {counts["split"]} split cubes | '
      f'missing {len(missing)} | SAT records {n_sat}')
print(f'log records {len(records)} (distinct ids {len(status)}) | records not in the tree {len(orphans)} | '
      f'tree nodes with a repeated id {len(used) - len(set(used))}')
for case, f, s in missing[:5]:
    print('  missing: case', case, 'cube', f, 'status', s)
ok = not missing and n_sat == 0 and not orphans and len(used) == len(set(used)) == len(records)
print('ALL OK' if ok else 'FAILED')
