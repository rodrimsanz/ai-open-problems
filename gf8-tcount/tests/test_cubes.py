"""The cube split loses no solution, and the coverage walk notices a missing leaf."""
import itertools
import json
import random
from helpers import canonical
from tcount.cubes import kids, cid, coverage, S


def brute_kids(r, fixed):
    """Every next row (2^r candidates) that keeps the columns sorted and passes the parity conditions."""
    row = 8 - len(fixed)
    out = []
    for pat in map(list, itertools.product((0, 1), repeat=r)):
        rows = [p for _, p in fixed] + [pat]
        cols = [tuple(q[j] for q in rows) for j in range(r)]
        if any(cols[j] > cols[j + 1] for j in range(r - 1)):     # prefixes of sorted columns are sorted
            continue
        if sum(pat) % 2 or any(sum(x & y for x, y in zip(pat, q)) % 2 for _, q in fixed):
            continue
        if any(sum(x & y & z for x, y, z in zip(qa, qb, pat)) % 2 != S(ra, rb, row)
               for (ra, qa), (rb, qb) in itertools.combinations(fixed, 2)):
            continue
        out.append(fixed + [(row, pat)])
    return out


def test_kids_equal_brute_force():
    rng = random.Random(0)
    calls = 0
    for r in range(4, 13):
        for _ in range(12):
            fixed = []
            for _ in range(rng.randrange(5)):
                ch = kids(r, fixed)
                if not ch:
                    break
                fixed = rng.choice(ch)
            a, b = kids(r, fixed), brute_kids(r, fixed)
            assert sorted(map(json.dumps, a)) == sorted(map(json.dumps, b))
            assert len(set(map(json.dumps, a))) == len(a)
            calls += 1
    assert calls > 50


def test_planted_solutions_lie_on_a_tree_path(planted):
    """Rows 8, 7, 6, 5 of every canonical 29-term solution (with or without a zero column) are children."""
    for D in planted:
        _, E = canonical(D)
        for r in (29, 30):
            cols = [0] * (r - 29) + E
            node = []
            for row in (8, 7, 6, 5):
                nxt = node + [(row, [(c >> row) & 1 for c in cols])]
                assert json.dumps(nxt) in {json.dumps(ch) for ch in kids(r, node)}
                node = nxt


def synthetic_status(r, cases):
    """A complete toy log: depth-2 cubes are leaves, except every 5th one, which is split into leaves."""
    status = {}
    for case in cases:
        for i, f in enumerate(f2 for f1 in kids(r, []) for f2 in kids(r, f1)):
            if i % 5:
                status[cid(case, r, f)] = 'UNSAT-VERIFIED'
            else:
                status[cid(case, r, f)] = 'TIMEOUT'
                for ch in kids(r, f):
                    status[cid(case, r, ch)] = 'UNSAT-VERIFIED'
    return status


def test_coverage_detects_gaps():
    r, cases = 12, [0, 1]
    status = synthetic_status(r, cases)
    counts, missing, used = coverage(r, cases, status)
    assert not missing and sorted(used) == sorted(status) and counts['leaf'] + counts['split'] == len(status)
    leaves = [k for k, v in status.items() if v == 'UNSAT-VERIFIED']
    for bad in ('drop', 'SAT', 'UNSAT-NOT-VERIFIED'):
        st = dict(status)
        k = random.Random(bad).choice(leaves)
        if bad == 'drop':
            del st[k]
        else:
            st[k] = bad
        assert len(coverage(r, cases, st)[1]) == 1
    st = dict(status)
    del st[next(k for k, v in status.items() if v == 'TIMEOUT')]       # a split cube without its record
    assert len(coverage(r, cases, st)[1]) == 1
    assert coverage(r, [0, 1, 2], status)[1]                           # a case with no records at all
