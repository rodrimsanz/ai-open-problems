"""Claim: the MRRW bound gives tau >= (8.18 - o(1)) m. A [tau, 3m, >= 2m+2] code has R = 1.5 delta, and
MRRW-1 R <= H(1/2 - sqrt(delta(1-delta))) forces delta <= delta*, i.e. tau >= (2/delta*) m."""
from math import log2, sqrt
def H(x): return 0 if x <= 0 or x >= 1 else -x * log2(x) - (1 - x) * log2(1 - x)
lo, hi = 0.01, 0.49
for _ in range(200):
    mid = (lo + hi) / 2
    if H(0.5 - sqrt(mid * (1 - mid))) - 1.5 * mid > 0: lo = mid
    else: hi = mid
print('MRRW-1: delta* = %.6f  => tau >= %.4f m' % (lo, 2 / lo))
print('ALL OK' if 2 / lo >= 8.18 else 'FAILED')
