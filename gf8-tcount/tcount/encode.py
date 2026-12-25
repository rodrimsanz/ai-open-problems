"""CNF encodings of "the signature tensor has a decomposition with r columns".

encode(case, r, fixed) is the encoding of the certified GF(8) search: a 9 x r 0/1 matrix Y whose columns
satisfy eq. (1), in strict lexicographic order (row 8 most significant), columns 1..r-1 nonzero (column 0 may
be zero, so sizes r-1 and r are covered together), Y avoids the orbits ORBS[0..case-1] and contains the
representative ORBS[case][0]. Optional fixed rows define a cube. XOR constraints are balanced trees of
Tseitin XOR gates.
Sizes <= 20 are excluded separately (Delsarte bound, tau >= 21).

encode_tensor(S, r) is a second, simpler encoding, used for the benchmark circuits (scripts/12): any symmetric
tensor S (diagonal entries allowed), XORs as chains, lex order by equality chains, no symmetry breaking.

Variable Y[a][j] (row a, column j) is number a*r + j + 1 in both encodings.
"""
import itertools
from .field import cubic, dense
from .group import ORBS, M, orbits_for


def encode(case, r, fixed=(), m=M, target=None):
    """GF(2^m) search instance (m = 3 in the paper; m = 2 only in the tests). Returns (nvars, clauses).

    Only for the tests (positive controls): target replaces the tensor by any symmetric n x n x n 0/1 array,
    and case=None drops the symmetry constraints. The defaults give the published CNF files."""
    n = 3 * m
    S = dense(n, cubic(m)) if target is None else target
    orbs = ORBS if m == M else orbits_for(m)
    cls = []
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]
    Y = [[new() for j in range(r)] for a in range(n)]

    def AND(xs):
        z = new()
        for x in xs:
            cls.append([-z, x])
        cls.append([z] + [-x for x in xs])
        return z

    def XOR(lits, val):
        lits = list(lits)
        while len(lits) > 1:
            nxt = []
            for i in range(0, len(lits) - 1, 2):
                a, b = lits[i], lits[i + 1]
                s = new()
                cls.extend([[-s, a, b], [-s, -a, -b], [s, -a, b], [s, a, -b]])
                nxt.append(s)
            if len(lits) % 2:
                nxt.append(lits[-1])
            lits = nxt
        cls.append([lits[0] if val else -lits[0]])

    # eq. (1): sum_j y_a = S_aaa, sum_j y_a y_b = S_aab, sum_j y_a y_b y_c = S_abc (mod 2); for the field
    # multiplier S_aaa = S_aab = 0
    P = {(a, b, j): AND([Y[a][j], Y[b][j]]) for a, b in itertools.combinations(range(n), 2) for j in range(r)}
    for a in range(n):
        XOR([Y[a][j] for j in range(r)], int(S[a, a, a]))
    for a, b in itertools.combinations(range(n), 2):
        XOR([P[(a, b, j)] for j in range(r)], int(S[a, a, b]))
    for a, b, c in itertools.combinations(range(n), 3):
        XOR([AND([P[(a, b, j)], Y[c][j]]) for j in range(r)], int(S[a, b, c]))
    # strict lex order: g_k = "first difference at position k (rows n-1..0), column j has 0, column j+1 has 1"
    order = list(range(n - 1, -1, -1))
    for j in range(r - 1):
        gs = []
        for k in range(n):
            g = new()
            a = order[k]
            cls.append([-g, -Y[a][j]])
            cls.append([-g, Y[a][j + 1]])
            for kk in range(k):
                b = order[kk]
                cls.append([-g, -Y[b][j], Y[b][j + 1]])
                cls.append([-g, Y[b][j], -Y[b][j + 1]])
            gs.append(g)
        cls.append(gs)
    for j in range(1, r):
        cls.append([Y[a][j] for a in range(n)])
    # symmetry case: no column in orbits 0..case-1, some column equal to the representative of orbit `case`
    if case is not None:
        for o in orbs[:case]:
            for p in o:
                for j in range(r):
                    cls.append([(-Y[a][j] if (p >> a) & 1 else Y[a][j]) for a in range(n)])
        rep = orbs[case][0]
        cls.append([AND([Y[a][j] if (rep >> a) & 1 else -Y[a][j] for a in range(n)]) for j in range(r)])
    for row, pat in fixed:
        for j, b in enumerate(pat):
            cls.append([Y[row][j] if b else -Y[row][j]])
    return nv[0], cls


def encode_tensor(S, r):
    """Any symmetric 0/1 tensor S (n x n x n): r columns, strict lex order, columns 1..r-1 nonzero.

    Returns (nvars, clauses, Y) with Y[a][j] the variable of row a, column j."""
    n = S.shape[0]
    cls = []
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]
    Y = [[new() for j in range(r)] for a in range(n)]

    def AND(*xs):
        z = new()
        for x in xs:
            cls.append([-z, x])
        cls.append([z] + [-x for x in xs])
        return z
    P = {}
    for a, b in itertools.combinations(range(n), 2):
        for j in range(r):
            P[(a, b, j)] = AND(Y[a][j], Y[b][j])

    def XOR(lits, val):
        # chain: s_1 = l_1, s_i = s_{i-1} xor l_i, and the last one equals val
        if not lits:
            if val:
                cls.append([])
            return
        cur = lits[0]
        for lit in lits[1:]:
            s = new()
            cls.extend([[-s, cur, lit], [-s, -cur, -lit], [s, -cur, lit], [s, cur, -lit]])
            cur = s
        cls.append([cur] if val else [-cur])
    for a, b, c in itertools.combinations_with_replacement(range(n), 3):
        if a == b == c:
            lits = [Y[a][j] for j in range(r)]
        elif a == b or b == c:
            u, v = (a, c) if a == b else (a, b)
            lits = [P[(u, v, j)] for j in range(r)]
        else:
            lits = [AND(P[(a, b, j)], Y[c][j]) for j in range(r)]
        XOR(lits, int(S[a, b, c]))
    # strict lex order, row n-1 most significant: eq_k = "columns j and j+1 agree on the first k+1 rows"
    rows = list(range(n - 1, -1, -1))
    for j in range(r - 1):
        A = [Y[a][j] for a in rows]
        B = [Y[a][j + 1] for a in rows]
        eq = None
        for k in range(n):
            cls.append(([-eq] if eq else []) + [-A[k], B[k]])
            e = new()
            if eq:
                cls.append([-e, eq])
            cls.extend([[-e, -A[k], B[k]], [-e, A[k], -B[k]]])
            base = [] if eq is None else [-eq]
            cls.extend([base + [e, A[k], B[k]], base + [e, -A[k], -B[k]]])
            eq = e
        cls.append([-eq])
    for j in range(1, r):
        cls.append([Y[a][j] for a in range(n)])
    return nv[0], cls, Y


def decode(model, n, r):
    """Columns (int bitmasks) of Y from a SAT model, for either encoding."""
    true = {x for x in model if x > 0}
    return [sum(1 << a for a in range(n) if a * r + j + 1 in true) for j in range(r)]


def dimacs(nv, cls):
    """DIMACS text of a CNF (the exact format whose SHA-256 is published)."""
    return f'p cnf {nv} {len(cls)}\n' + ''.join(' '.join(map(str, c)) + ' 0\n' for c in cls)
