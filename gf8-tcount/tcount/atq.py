"""The AlphaTensor-Quantum GF(8) decompositions in our coordinates.

AlphaTensor-Quantum uses another basis of the 9 qubits. basis_change finds, with a SAT solver, a matrix A
in GL_9(F2) that maps our tensor onto theirs; a factor u in their basis is y = (A^T)^{-1} u in ours.
The search only finds A; scripts/09 then checks the change of basis and every mapped decomposition directly.
"""
import itertools
import numpy as np
from pysat.solvers import Solver
from .field import cubic, dense, rank2, row_ints, reduce_factors, tensor_of

N = 9


def basis_change(S_ours, S_theirs):
    """A 0/1 matrix A with sum_abc S_ours[a,b,c] A[a,i] A[b,j] A[c,k] = S_theirs[i,j,k] (mod 2), or None."""
    n = S_ours.shape[0]
    cls = []
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]
    A = [[new() for _ in range(n)] for _ in range(n)]
    def xor2(a, b):
        z = new()
        cls.extend([[-z, a, b], [-z, -a, -b], [z, -a, b], [z, a, -b]])
        return z
    support = list(zip(*np.nonzero(S_ours)))
    for i, j, k in itertools.combinations_with_replacement(range(n), 3):
        ws = []                                      # the products A_ai A_bj A_ck, then a balanced XOR tree
        for a, b, c in support:
            w = new()
            xs = [A[a][i], A[b][j], A[c][k]]
            cls.extend([[-w, x] for x in xs] + [[w] + [-x for x in xs]])
            ws.append(w)
        while len(ws) > 1:
            ws = [xor2(ws[t], ws[t + 1]) for t in range(0, len(ws) - 1, 2)] + ws[len(ws) - len(ws) % 2:]
        cls.append([ws[0]] if S_theirs[i, j, k] else [-ws[0]])
    with Solver(name='glucose4', bootstrap_with=cls) as s:
        if not s.solve():
            return None
        true = {v for v in s.get_model() if v > 0}
    return np.array([[int(A[a][i] in true) for i in range(n)] for a in range(n)], dtype=np.int64)


def solve2(M, b):
    """Solve M y = b over F2 for an invertible 0/1 matrix M."""
    n = len(M)
    R = [[int(x) & 1 for x in row] + [int(v) & 1] for row, v in zip(M, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if R[r][c])
        R[c], R[p] = R[p], R[c]
        for r in range(n):
            if r != c and R[r][c]:
                R[r] = [x ^ y for x, y in zip(R[r], R[c])]
    return [R[i][n] for i in range(n)]


def gf8_decompositions(npz_path):
    """(A, decompositions): the published 29-term decompositions in our basis (sorted lists of ints)."""
    D = np.load(npz_path)['gf_2pow3_mult_comp2'].astype(np.int64)
    S_theirs = tensor_of(reduce_factors(D[0]))
    A = basis_change(dense(N, cubic(3)), S_theirs)
    assert A is not None and rank2(row_ints(A)) == N
    out = []
    for Y in D:
        cols = []
        for u in reduce_factors(Y):
            y = solve2(A.T, u)
            cols.append(sum(bit << i for i, bit in enumerate(y)))
        out.append(sorted(cols))
    return A, out
