"""Exact check of the Delsarte certificates in data/crypto_field_certificates.json (m = 163, ..., 571).

For length n, distance d = 2m+2, integer t and rational a = p/q < d, let
    f(x) = A(x) B(x),  A = K_(t+1)(x) K_t(a) - K_t(x) K_(t+1)(a),  B = sum_(i <= t) K_i(x) K_i(a) / C(n, i).
If f = sum_k f_k K_k with f_0 > 0, f_k >= 0, and f(w) <= 0 for d <= w <= n, then every code of length n and
distance >= d has at most f(0) / f_0 words (Delsarte). If f(0) / f_0 < 2^(3m), no code of length <= n (pad
with zeros) is a row code of Theorem 1, so tau >= n + 1. Only integer and rational arithmetic is used.
"""
import json
import sys
from fractions import Fraction
from math import comb, lcm, log2
from pathlib import Path

from check_lower_bounds import krawtchouk

DATA = Path(__file__).resolve().parent.parent / "data" / "crypto_field_certificates.json"


def krawtchouk_values(n, kmax, x):
    """Yield (k, [K_k(x) for x in xs]) for k = 0..kmax by (k+1) K_(k+1) = (n-2x) K_k - (n-k+1) K_(k-1)."""
    prev, cur = [1] * len(x), [n - 2 * v for v in x]
    yield 0, prev
    for k in range(1, kmax + 1):
        yield k, cur
        nxt = [((n - 2 * v) * c - (n - k + 1) * p) for v, c, p in zip(x, cur, prev)]
        if isinstance(x[0], int):
            assert all(v % (k + 1) == 0 for v in nxt)
            nxt = [v // (k + 1) for v in nxt]
        else:
            nxt = [v / (k + 1) for v in nxt]
        prev, cur = cur, nxt


def check(m, n, t, p, q, claim):
    d, a = 2 * m + 2, Fraction(p, q)
    Ka = [Fraction(v[0]) for _, v in krawtchouk_values(n, t + 1, [a])]
    c = [Ka[i] / comb(n, i) for i in range(t + 1)]
    L = lcm(*(v.denominator for v in c))
    L2 = lcm(Ka[t].denominator, Ka[t + 1].denominator)
    alpha, beta = int(Ka[t] * L2), int(Ka[t + 1] * L2)
    xs = list(range(n + 1))
    LB, Kt = [0] * (n + 1), None
    for k, K in krawtchouk_values(n, t + 1, xs):
        if k <= t:
            ck = int(c[k] * L)
            LB = [s + ck * v for s, v in zip(LB, K)]
        if k == t:
            Kt = K
        if k == t + 1:
            F = [(K1 * alpha - K0 * beta) * b for K1, K0, b in zip(K, Kt, LB)]   # F = L L2 f, integer
    W = [comb(n, x) * F[x] for x in xs]
    G = [sum(w * v for w, v in zip(W, K)) for _, K in krawtchouk_values(n, 2 * t + 2, xs)]  # G_k ~ C(n,k) f_k
    good = {"a < d": a < d, "f(w) <= 0 for d <= w <= n": all(F[w] <= 0 for w in range(d, n + 1)),
            "f_0 > 0, f_k >= 0": G[0] > 0 and all(g >= 0 for g in G[1:]),
            "f_(2t+2) = 0 (degree check)": G[2 * t + 2] == 0,
            "f(0)/f_0 < 2^(3m)": F[0] * 2 ** n < 2 ** (3 * m) * G[0], "claim = n + 1": claim == n + 1}
    bound = Fraction(F[0] * 2 ** n, G[0])
    return all(good.values()), good, bound


def main(ms=None):
    ok = all(krawtchouk_values_ok(n) for n in (7, 12, 20))
    print(f"recurrence agrees with the sum formula and satisfies orthogonality (n = 7, 12, 20): {ok}")
    for cert in json.loads(DATA.read_text()):
        if ms and cert["m"] not in ms:
            continue
        good, detail, bound = check(**cert)
        ok &= good
        log_bound = log2(bound.numerator) - log2(bound.denominator) if bound > 0 else float("nan")
        print(f"m = {cert['m']}: a code of length {cert['n']} and distance >= {2 * cert['m'] + 2} has at most"
              " "
              f"2^{log_bound:.2f} < 2^{3 * cert['m']} words, so tau >= {cert['claim']}: {good}")
        if not good:
            print("   ", detail)
    print("ALL OK" if ok else "FAILED")
    return ok


def krawtchouk_values_ok(n):
    xs = list(range(n + 1))
    rows = [K for _, K in krawtchouk_values(n, n, xs)]
    same = all(rows[k][x] == krawtchouk(k, x, n) for k in range(n + 1) for x in xs)
    orth = all(sum(comb(n, x) * rows[i][x] * rows[j][x] for x in xs) == (2 ** n * comb(n, i) if i == j else 0)
               for i in range(n + 1) for j in range(n + 1))
    return same and orth


if __name__ == "__main__":
    raise SystemExit(0 if main([int(v) for v in sys.argv[1:]]) else 1)
