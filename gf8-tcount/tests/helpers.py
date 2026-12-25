"""Small helpers shared by the tests."""
import os
from tcount.group import G, ORBS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data')
ORBIT = {y: i for i, o in enumerate(ORBS) for y in o}


def in_case(D, case):
    """Specification of a symmetry case: D avoids the orbits < case and contains the case representative."""
    return min(ORBIT[y] for y in D) == case and ORBS[case][0] in D


def canonical(D):
    """Image of D under G that contains the representative of its first orbit: (case, sorted list)."""
    i = min(ORBIT[y] for y in D)
    y0 = next(y for y in D if ORBIT[y] == i)
    g = next(g for g in G if g[y0] == ORBS[i][0])
    return i, sorted(g[y] for y in D)


def assignment(cols, r, n=9):
    """SAT assumptions that fix Y to the given columns (the variable of row a, column j is a*r + j + 1)."""
    return [(a * r + j + 1) * (1 if (cols[j] >> a) & 1 else -1) for a in range(n) for j in range(r)]
