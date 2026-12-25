"""Controls for sat_gf8.py: the group, known answers for GF(4), and the 29- and 39-term solutions as tests.

0. Brute force, m = 2, t = 3: for every case and every assignment of the free columns, the CNF is satisfiable
   iff the parity conditions and the symmetry conditions hold (true and planted parity targets).
1. The group in the basis of C: distinct linear maps that preserve the tensor; orbit sizes.
2. GF(4) (tau = 17): t = 16 is UNSAT in every case (DRAT-checked); at t = 17 exactly those cases are SAT that
   the exhaustive list of 17-term solutions (gf4_exhaustive.py) predicts.
3. GF(8): the 29-term solution of data/, mapped to each normal form (t = 29 and 30, both orbit orders, also
   after random group elements), is accepted; a one-bit change of it is rejected.
4. GF(8): with column 0 and k of the other columns fixed, the solver finds the rest (k = 14, 7).
5. GF(16): the 39-term solution of data/ is accepted (group of order 5400).
"""
import itertools
import random

from pysat.solvers import Solver

from check_upper_bounds import load, signature_tensor, tensor_identity
from gf4_exhaustive import coset_of_solutions
from sat_gf8 import conditions, encode, group_c_basis, normal_form, ordered_orbits, preserves, run_case, solve
from check_lower_bounds import apply


def fixed_units(x, columns, which):
    """Unit literals that fix the columns with index in `which` (index 0 is the constant column)."""
    return [x[j][k] if columns[j] >> k & 1 else -x[j][k] for j in which for k in range(len(x[1]))]


def brute_force(G, rng, m=2, t=3):
    """Compare the CNF with a direct evaluation on all assignments of columns 1..t-1."""
    n, mismatches = 3 * m, 0
    for order in ("asc", "desc"):
        orbs = ordered_orbits(m, G, order)
        for case, orb in enumerate(orbs):
            rep, forbidden = orb[0], {v for o in orbs[:case] for v in o} | {orb[0]}
            allowed = [v for v in range(1, 2 ** n) if v not in forbidden]
            planted = [rep] + sorted(rng.sample(allowed, t - 1))            # a solution of the planted target
            for target in (conditions(m), [(s, sum(all(y >> v & 1 for v in s) for y in planted) % 2)
                                           for s, _ in conditions(m)]):
                cnf, x = encode(m, t, case, orbs, target)
                with Solver(name="cadical153", bootstrap_with=cnf.clauses) as solver:
                    for cols in itertools.product(range(2 ** n), repeat=t - 1):
                        ys = [rep, *cols]
                        par = all(sum(all(y >> v & 1 for v in s) for y in ys) % 2 == r for s, r in target)
                        sym = all(c not in forbidden for c in cols)
                        sym &= all(a < b or a == b == 0 for a, b in zip(cols, cols[1:]))
                        units = fixed_units(x, ys, range(1, t))
                        mismatches += solver.solve(assumptions=units) != (par and sym)
    return mismatches


def main():
    ok, rng = True, random.Random(1)
    groups = {m: group_c_basis(m) for m in (2, 3, 4)}
    bad = brute_force(groups[2], rng)
    ok &= bad == 0
    print(f"0. brute force, m = 2, t = 3, 4 cases x 2 orders x 2 targets x 4096 assignments: {bad} "
          "mismatches")
    for m in (2, 3, 4):
        G, S = groups[m], signature_tensor(m)
        good = len(set(G)) == len(G) and all(preserves(h, S) for h in G)
        ok &= good
        print(f"1. m = {m}: {len(G)} distinct maps, all preserve the tensor: {good}; orbit sizes "
              f"{[len(o) for o in ordered_orbits(m, G, 'asc')]}")

    weights, coset, _, _ = coset_of_solutions()
    best = [[i + 1 for i in range(63) if int(u) >> i & 1] for u in coset[weights == 17]]
    for order in ("asc", "desc"):
        orbs = ordered_orbits(2, groups[2], order)
        predicted = sorted({normal_form(Y, groups[2], orbs, 17)[0] for Y in best})
        cases = range(len(orbs))
        unsat16 = all(run_case(2, 16, c, order, log=False).get("drat_trim") == "s VERIFIED" for c in cases)
        runs = [run_case(2, 17, c, order, log=False) for c in cases]
        sat17 = [c for c, r in zip(cases, runs) if r["result"] == "SATISFIABLE" and r["valid_decomposition"]]
        ok &= unsat16 and sat17 == predicted
        print(f"2. GF(4), {order}: t = 16 UNSAT in all cases, DRAT verified: {unsat16}; t = 17 SAT in cases "
              f"{sat17}, predicted by the {len(best)} exhaustive solutions: {predicted}")

    G, Y0 = groups[3], load(3)
    for order in ("asc", "desc"):
        orbs = ordered_orbits(3, G, order)
        for t in (29, 30):
            for trial in range(4):
                g = G[0] if trial == 0 else rng.choice(G)
                case, cols = normal_form([apply(g, y) for y in Y0], G, orbs, t)
                cnf, x = encode(3, t, case, orbs)
                accepted = solve(cnf, x, "accept", fixed_units(x, cols, range(1, t)), proof=False)["result"]
                j, k = rng.randrange(1, t), rng.randrange(9)
                bad = cols.copy()
                bad[j] ^= 1 << k
                rejected = solve(cnf, x, "reject", fixed_units(x, bad, range(1, t)), proof=False)["result"]
                good = (accepted, rejected) == ("SATISFIABLE", "UNSATISFIABLE")
                good &= not tensor_identity(bad, 3)
                ok &= good
                print(f"3. GF(8), {order}, t = {t}, start {trial}: case {case}, solution accepted, one-bit "
                      f"change rejected: {good}")
        case, cols = normal_form(Y0, G, orbs, 29)
        cnf, x = encode(3, 29, case, orbs)
        for k in (14, 7):
            r = solve(cnf, x, "find", fixed_units(x, cols, range(1, k + 1)), proof=False, timeout=600)
            found = r["result"] == "SATISFIABLE" and tensor_identity([cols[0]] + r["columns"], 3)
            ok &= found
            print(f"4. GF(8), {order}, t = 29, case {case}: {k} of 28 columns fixed, solver found a valid "
                  f"completion: {found} ({r['solve_s']} s)")

    orbs = ordered_orbits(4, groups[4], "asc")
    case, cols = normal_form(load(4), groups[4], orbs, 39)
    cnf, x = encode(4, 39, case, orbs)
    good = solve(cnf, x, "accept16", fixed_units(x, cols, range(1, 39)), proof=False)["result"]
    good = good == "SATISFIABLE"
    ok &= good
    print(f"5. GF(16), t = 39, case {case}: the 39-term solution is accepted: {good}")
    print("ALL OK" if ok else "FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
