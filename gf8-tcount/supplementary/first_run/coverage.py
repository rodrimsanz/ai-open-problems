"""Coverage of the first (CryptoMiniSat) run: rebuild the cube tree from the logs and check that every leaf is UNSAT
and none is missing. Expected: r<=26: 10 250 roots, 508 954 UNSAT leaves, 562 splits; r=28: 3 400 roots,
5 061 613 UNSAT leaves, 2 602 splits; 0 missing, 0 SAT.  (Log format: '<cube id> <status>', status UNSAT/TIMEOUT.)"""
import collections, lzma, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from tcount import cubes as C
here = os.path.dirname(os.path.abspath(__file__)); ok = True
EXP = {'r_le26': (10250, 508954, 562), 'r28': (3400, 5061613, 2602)}
for label, RS in (('r_le26', [16, 18, 20, 22, 24, 26]), ('r28', [28])):
    st = {}
    for l in lzma.open(os.path.join(here, f'cms_{label}.txt.xz'), 'rt'):
        i, s = l.split(); st[i] = s
    tally = collections.Counter(); roots = 0
    for r in RS:
        for case in range(5):
            stack = [b for a in C.kids(r, []) for b in C.kids(r, a)]; roots += len(stack)
            while stack:
                f = stack.pop(); s = st.get(C.cid(case, r, f), '')
                if 'UNSAT' in s: tally['UNSAT_leaf'] += 1
                elif s == 'TIMEOUT': tally['split'] += 1; stack.extend(C.kids(r, f))
                else: tally['MISSING'] += 1
    good = (roots, tally['UNSAT_leaf'], tally['split']) == EXP[label] and tally['MISSING'] == 0
    print(label, 'roots', roots, dict(tally), 'SAT in log:', sum('SAT' == v for v in st.values()), '->', good, flush=True); ok &= good
print('ALL OK' if ok else 'FAILED')
