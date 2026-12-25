"""Claim (table of Section 2): Delsarte LP certificates give tau(GF(2^m)) >= 14,21,29,36,44,51,59,67,74 (m=2..10).

Each certificate c_1..c_n (n = bound - 1) is checked in exact rational arithmetic: c_i >= 0 and
f(w) = 1 + sum_i c_i K_i(w)/C(n,i) <= 0 for every even w in [2m+2, n]  =>  every even code of length n with minimum
distance >= 2m+2 has at most 1 + sum c_i < 2^{3m} words, so by Theorem 1 no decomposition with n terms exists
(shorter ones are excluded too, since appending zero columns keeps the code even with the same distance).
Krawtchouk numbers are computed twice, by the alternating sum and by polynomial multiplication.
Option --lp: also confirm with HiGHS (float) that each entry is the optimum of the Delsarte LP."""
import json, math, os, sys
from fractions import Fraction as F
from _path import DATA
EXPECT = {2: 14, 3: 21, 4: 29, 5: 36, 6: 44, 7: 51, 8: 59, 9: 67, 10: 74}
def kraw_sum(n, i, w): return sum((-1) ** j * math.comb(w, j) * math.comb(n - w, i - j) for j in range(i + 1))
def kraw_table(n):
    K = []
    for w in range(n + 1):
        p = [1]
        for _ in range(w): p = [a - b for a, b in zip(p + [0], [0] + p)]
        for _ in range(n - w): p = [a + b for a, b in zip(p + [0], [0] + p)]
        K.append(p)
    return K
def lp_max(n, d):
    import numpy as np
    from scipy.optimize import linprog
    K = kraw_table(n); W = [w for w in range(d, n + 1) if w % 2 == 0]
    A = [[-K[w][i] / math.comb(n, i) for w in W] for i in range(1, n + 1)]
    r = linprog(-np.ones(len(W)), A_ub=A, b_ub=[1.0] * n, bounds=[(0, None)] * len(W), method='highs')
    return 1 - r.fun if r.status == 0 else float('inf')
D = json.load(open(os.path.join(DATA, 'delsarte_certificates.json')))
ok_all = True
for ms, v in sorted(D.items(), key=lambda kv: int(kv[0])):
    m = int(ms); n = v['n_ruled_out']; d = 2 * m + 2; c = [F(x) for x in v['coeffs_b_i_times_binom']]
    K = kraw_table(n)
    same = all(K[w][i] == kraw_sum(n, i, w) for w in range(n + 1) for i in range(n + 1))
    ok = len(c) == n + 1 and c[0] == 0 and all(x >= 0 for x in c)
    ok &= all(1 + sum(c[i] * F(K[w][i], math.comb(n, i)) for i in range(1, n + 1) if c[i]) <= 0 for w in range(d, n + 1, 2))
    val = 1 + sum(c[1:]); ok &= val < 2 ** (3 * m) and n + 1 == EXPECT[m] and same
    msg = f'm={m}: rules out length {n}, size bound {float(val):.6g} < 2^{3*m}: {ok}  => tau >= {n+1}'
    if '--lp' in sys.argv:
        nn = 3 * m
        while lp_max(nn, d) < 2 ** (3 * m) * (1 - 1e-9): nn += 1
        msg += f' | LP optimum: smallest feasible length {nn} (equal: {nn == n + 1})'
    print(msg, flush=True); ok_all &= ok
print('ALL OK' if ok_all else 'FAILED')
