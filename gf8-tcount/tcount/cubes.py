"""Cube splitting for the GF(8) search: fix rows 8, 7, 6, ... of the 9 x r matrix one at a time.

A cube is a list of fixed rows [(row, pattern), ...]. kids(r, cube) lists EVERY pattern of the next row that
is compatible with the strict lex order of the columns and with necessary parity conditions:
  * lex order: inside each block of columns with equal prefix the next row is 0...01...1 (only the count of
    ones is free);
  * eq. (1) restricted to the fixed rows: even row weight, even pairwise products with every fixed row,
    triple products with every pair of fixed rows equal to S.
Every solution in a cube therefore lies in exactly one of its children (tested against brute force in tests/).
"""
import hashlib
import itertools
import json
from .field import cubic, entry

M = 3
_T = cubic(M)


def S(a, b, c):
    """Entry S_abc of the GF(8) signature tensor."""
    return entry(_T, a, b, c)


def kids(r, fixed, m=M):
    """Children of a cube: all admissible patterns of the next row (see the module docstring)."""
    n = 3 * m
    row = n - 1 - len(fixed)
    triples = _T if m == M else cubic(m)
    keys = [tuple(p[j] for _, p in fixed) for j in range(r)]
    blocks = []
    s = 0
    for j in range(1, r + 1):
        if j == r or keys[j] != keys[s]:
            blocks.append((s, j))
            s = j
    # The fixed rows are constant on a block, so each parity condition only sees the parity of the number of
    # ones in each block. Bit 0 of a mask: row weight; then one bit per fixed row; then one per pair of them.
    pairs = list(itertools.combinations(range(len(fixed)), 2))
    want = sum(entry(triples, fixed[t][0], fixed[u][0], row) << (1 + len(fixed) + i)
               for i, (t, u) in enumerate(pairs))
    sig = []
    for s, e in blocks:
        v = keys[s]
        sig.append(1 | sum(v[t] << (1 + t) for t in range(len(fixed)))
                   | sum((v[t] & v[u]) << (1 + len(fixed) + i) for i, (t, u) in enumerate(pairs)))
    out = []
    for cnt in itertools.product(*[range(e - s + 1) for s, e in blocks]):
        mask = 0
        for k, g in zip(cnt, sig):
            if k & 1:
                mask ^= g
        if mask != want:
            continue
        pat = [0] * r
        for (s, e), k in zip(blocks, cnt):
            for j in range(e - k, e):
                pat[j] = 1
        out.append(fixed + [(row, pat)])
    return out


def cid(case, r, fixed):
    """Cube identifier used in the logs: first 16 hex digits of md5(json([case, r, fixed]))."""
    return hashlib.md5(json.dumps([case, r, fixed]).encode()).hexdigest()[:16]


def walk(r, cases, status, root_depth=2, m=M):
    """Walk the cube tree from the empty cube; yield (case, cube, status) for cubes of depth >= root_depth.

    status maps cube id -> 'UNSAT-VERIFIED' (proved leaf) or 'TIMEOUT' (split into its kids). Cubes of depth
    < root_depth are always split; a cube with any other status (or none) is yielded and not split."""
    stack = [(case, []) for case in reversed(cases)]
    while stack:
        case, f = stack.pop()
        if len(f) >= root_depth:
            s = status.get(cid(case, r, f))
            yield case, f, s
            if s != 'TIMEOUT':
                continue
        stack.extend((case, ch) for ch in reversed(kids(r, f, m)))


def coverage(r, cases, status, root_depth=2, m=M):
    """Check that every solution is covered by a proved leaf. Returns (counts, missing, ids of cubes reached).

    The tree is complete iff missing == [] (missing lists the cubes with no usable status)."""
    counts = {'leaf': 0, 'split': 0}
    missing = []
    used = []
    for case, f, s in walk(r, cases, status, root_depth, m):
        used.append(cid(case, r, f))
        if s == 'UNSAT-VERIFIED':
            counts['leaf'] += 1
        elif s == 'TIMEOUT':
            counts['split'] += 1
        else:
            missing.append((case, f, s))
    return counts, missing, used
