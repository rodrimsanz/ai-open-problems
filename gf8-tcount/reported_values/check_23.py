"""The reported T-count 23 for GF(2^3) (arXiv:2407.08695, Table 3, "Ref. [61] & FastTODD"): rebuild the input
circuit, check that it multiplies in GF(8), run our own FastTODD on it many times and check every output.
Usage: python check_23.py [runs]   (default 200 runs per input; about 2 minutes on one core)
"""
import sys
from collections import Counter

from circuits import (ccz_forms, cubic_monomials, equal_up_to_clifford, generator_gates, is_multiplier,
                      karatsuba_ccz, karatsuba_gates, merged_ccz, parity_table, product_table,
                      reduction_columns, restrict, signature, target, zero_divisors)
from fasttodd import fasttodd

FIELDS = {0b1011: "x^3+x+1", 0b1101: "x^3+x^2+1"}


def runs_on(P, nv, runs, mons=None):
    """Histogram of FastTODD T-counts. Each output must keep the signature of P; with mons given, its
    restriction to the 9 data qubits must also implement the GF(8) cubic, and a count below 29 is printed."""
    want = signature(P, nv)
    hist = Counter()
    for seed in range(runs):
        R = fasttodd(P, nv, seed)
        assert signature(R, nv) == want
        if mons is not None:
            assert signature(restrict(R, 511), 9) == target(mons, 9)
            if len(R) < 29:
                print("   FEWER THAN 29 T GATES:", sorted(R))
        hist[len(R)] += 1
    return dict(sorted(hist.items()))


def main():
    runs = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    print("1. Input circuits rebuilt from arXiv:2501.16136 (Table 3 of arXiv:2407.08695: 6 CCZ for n = 3)")
    inputs = []
    for poly, name in FIELDS.items():
        B = product_table(reduction_columns(poly), 3)
        mons = cubic_monomials(B, 3)
        cz = karatsuba_ccz(reduction_columns(poly), 3)
        P9 = parity_table(cz)
        ok9 = is_multiplier(karatsuba_gates(cz, 3), 9, 3, B) and signature(P9, 9) == target(mons, 9)
        gates = generator_gates(poly)
        cz12, undone = ccz_forms(gates, 12)
        P12 = parity_table(cz12)
        ok12 = undone and is_multiplier(gates, 12, 3, B)
        print(f"   {name}: recursion on 9 qubits: {len(cz)} CCZ, {merged_ccz(cz)} after merging equal "
              f"controls, {len(P9)} T gates, multiplier on all 512 inputs: {ok9}")
        print(f"   {name}: published generator, 12 qubits (3 clean ancillas): {len(cz12)} CCZ "
              f"({merged_ccz(cz12)} merged), {len(P12)} T gates ({len(restrict(P12, 511))} with ancillas "
              f"fixed to 0), multiplier on all 512 inputs with ancillas restored: {ok12}")
        inputs.append((name, mons, P9, P12))
    print(f"\n2. Our FastTODD, {runs} runs per input with random tie-breaks; histogram T-count: runs")
    for name, mons, P9, P12 in inputs:
        print(f"   {name}, 9-qubit input: {runs_on(P9, 9, runs, mons)}")
        print(f"   {name}, 12-qubit input (ancillas left free): {runs_on(P12, 12, runs // 4, mons)}")
        best = min((fasttodd(P9, 9, s) for s in range(5)), key=len)
        print(f"   {name}: a best output passes the direct test on all 512 inputs: "
              f"{equal_up_to_clifford(best, mons, 9)}")
    print("\n3. Calibration on other rows of Table 3 (reported: n = 2: 17 T, 3 CCZ; n = 4: 43 T, 9 CCZ)")
    for poly in (0b111, 0b10011):
        n = poly.bit_length() - 1
        cz = karatsuba_ccz(reduction_columns(poly), n)
        P = parity_table(cz)
        hist = runs_on(P, 3 * n, 20 if n == 2 else 10)
        print(f"   n = {n}: {merged_ccz(cz)} CCZ, our FastTODD {hist}")
    print("\n4. Wrong reduction columns (images of x^3 and x^4) in the same recursion")
    fields, best = [], {}
    for q0 in range(8):
        for q1 in range(8):
            B = product_table([q0, q1], 3)
            if not zero_divisors(B):
                fields.append((q0, q1))
                continue
            P = parity_table(karatsuba_ccz([q0, q1], 3))
            best[q0, q1] = min(len(fasttodd(P, 9, s)) for s in range(3))
    low = sorted(k for k, v in best.items() if v <= 23)
    print(f"   {len(fields)} of 64 choices give a field: {fields}; the other {len(best)} have zero divisors")
    counts = dict(sorted(Counter(best.values()).items()))
    print(f"   our FastTODD on those 62 (3 runs each), best T-count: number of choices {counts}; "
          f"{len(low)} reach <= 23")


if __name__ == "__main__":
    main()
