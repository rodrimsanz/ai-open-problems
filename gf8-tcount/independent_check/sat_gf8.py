"""Own SAT encoding of "tau(GF(2^m)) <= t ?", solved with CaDiCaL; UNSAT proofs are checked by drat-trim.

Model, from the definitions. A CNOT+T circuit with parities Y applies exp(i pi f(x) / 4), f(x) = sum_y (y.x).
Since y.x = sum over nonempty s in y of (-2)^(|s|-1) prod_(v in s) x_v, f = 4 C(x) + (diagonal Clifford) mod 8
holds iff, for every set s of 1, 2 or 3 variables,
    #{y in Y : s is contained in y} = [s is a monomial of C]   (mod 2).
We use t columns that may be zero or repeated. Equal columns cancel in pairs: a solution exists iff tau <= t.

Symmetry breaking (own choice). G is the group of check_lower_bounds.py (order 882 for m = 3), written in the
basis of C(a, b, c) = c.(ab), with orbits O_0, O_1, ... on nonzero vectors and representatives r_i = min O_i.
Case i: column 0 is r_i, no other column is in O_j (j < i) or equals r_i, and columns 1..t-1 are sorted as
integers, strictly except for zero columns. Any solution Y lies in some case after a map g in G: take the
first orbit O_i that Y meets and g with g(y) = r_i for some y in Y.
"""
import hashlib
import itertools
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from check_lower_bounds import apply, orbits, symmetry_group, trace_change, transpose
from check_upper_bounds import bits, load, monomials, signature_tensor, tensor_identity

HERE = Path(__file__).resolve().parent
WORK = Path(os.environ.get("WORK", tempfile.gettempdir())) / "gf8-independent"  # formulas and proofs
CADICAL = os.environ.get("CADICAL", "cadical")  # path of the CaDiCaL program, version 1.9.5
DRAT_TRIM = os.environ.get("DRAT_TRIM", "drat-trim")
LOG = HERE / "sat_results.jsonl"


def group_c_basis(m):
    """The group acting on decompositions of C, y -> Phi^T g^T Phi^-T y (tuples of images of unit vectors)."""
    n = 3 * m
    phiT = transpose(trace_change(m))
    back = {apply(phiT, y): y for y in range(2 ** n)}
    phiT_inv = tuple(back[1 << v] for v in range(n))
    gts = [transpose(g) for g in symmetry_group(m)]
    return [tuple(apply(phiT, apply(gt, apply(phiT_inv, 1 << v))) for v in range(n)) for gt in gts]


def preserves(h, S):
    M = bits(list(h), S.shape[0]).T                                 # column v = image of e_v
    return np.array_equal(np.einsum("ia,jb,kc,abc->ijk", M, M, M, S) % 2, S)


def ordered_orbits(m, G, order):
    """Orbits of G on nonzero vectors; 'asc' = smallest orbits first, 'desc' = largest first."""
    orbs = orbits(G, 3 * m)
    return orbs if order == "asc" else sorted(orbs, key=lambda o: (-len(o), o[0]))


def conditions(m):
    """(set of variables, parity) for every set of 1 to 3 variables."""
    monos = set(monomials(m))
    sets = [s for k in (1, 2, 3) for s in itertools.combinations(range(3 * m), k)]
    return [(s, int(len(s) == 3 and s in monos)) for s in sets]


class CNF:
    def __init__(self):
        self.nv, self.clauses = 0, []

    def new(self):
        self.nv += 1
        return self.nv

    def AND(self, a, b):
        c = self.new()
        self.clauses += [[-c, a], [-c, b], [c, -a, -b]]
        return c

    def xor(self, lits, rhs):
        """XOR of lits = rhs, cut into pieces of at most 4 literals (direct CNF for each piece)."""
        while len(lits) > 4:
            aux = self.new()
            self.xor_direct(lits[:3] + [aux], 0)
            lits = [aux] + lits[3:]
        self.xor_direct(lits, rhs)

    def xor_direct(self, lits, rhs):
        for signs in itertools.product((0, 1), repeat=len(lits)):
            if sum(signs) % 2 != rhs:                                    # forbid this assignment
                self.clauses.append([-l if s else l for l, s in zip(lits, signs)])

    def text(self, extra=()):
        clauses = self.clauses + [list(c) for c in extra]
        lines = [" ".join(map(str, c)) + " 0\n" for c in clauses]
        return "".join([f"p cnf {self.nv} {len(clauses)}\n"] + lines)


def encode(m, t, case, orbs, conds=None):
    """CNF of case `case` with t columns. Returns (cnf, x); x[j][v] is the variable of bit v of column j >= 1.
    `conds` replaces the parity conditions (used only in the brute-force test of sat_controls.py)."""
    n, cnf, rep = 3 * m, CNF(), orbs[case][0]
    x = [None] + [[cnf.new() for _ in range(n)] for _ in range(t - 1)]
    pair = [{s: cnf.AND(col[s[0]], col[s[1]]) for s in itertools.combinations(range(n), 2)} for col in x[1:]]
    for s, rhs in conditions(m) if conds is None else conds:
        if len(s) == 1:
            terms = [col[s[0]] for col in x[1:]]
        elif len(s) == 2:
            terms = [p[s] for p in pair]
        else:
            terms = [cnf.AND(p[s[:2]], col[s[2]]) for p, col in zip(pair, x[1:])]
        cnf.xor(terms, rhs ^ int(all(rep >> v & 1 for v in s)))       # column 0 = rep is a constant
    forbidden = [v for o in orbs[:case] for v in o] + [rep]
    for col in x[1:]:
        for v in forbidden:
            cnf.clauses.append([-col[k] if v >> k & 1 else col[k] for k in range(n)])
    for a, b in zip(x[1:], x[2:]):                                       # a <= b, and a = b only if a = 0
        eq = None
        for k in reversed(range(n)):
            pre = [] if eq is None else [-eq]
            new = cnf.new()
            cnf.clauses += [pre + [-a[k], b[k]], pre + [a[k], b[k], new], pre + [-a[k], -b[k], new]]
            eq = new
        cnf.clauses += [[-eq, -a[k]] for k in range(n)]
    return cnf, x


def normal_form(Y, G, orbs, t):
    """Columns of the case that the solution Y (a set) is mapped to: (case, [r_i, sorted others, zeros])."""
    i = next(i for i, o in enumerate(orbs) if set(o) & set(Y))
    y = min(set(orbs[i]) & set(Y))
    h = next(h for h in G if apply(h, y) == orbs[i][0])
    rest = sorted(apply(h, u) for u in Y if u != y)
    return i, [orbs[i][0]] + [0] * (t - 1 - len(rest)) + rest


def solve(cnf, x, name, units=(), proof=True, timeout=None):
    """Run CaDiCaL (and drat-trim on UNSAT). Returns a dict; 'columns' holds a found solution."""
    WORK.mkdir(parents=True, exist_ok=True)
    text = cnf.text([[u] for u in units])
    path, prf = WORK / f"{name}.cnf", WORK / f"{name}.drat"
    path.write_text(text)
    cmd = [CADICAL, "-q", str(path)] + ([str(prf)] if proof else [])
    cmd += ["-t", str(timeout)] if timeout else []
    t0 = time.time()
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    res = {"vars": cnf.nv, "clauses": len(cnf.clauses) + len(units), "solve_s": round(time.time() - t0, 1),
           "cnf_sha256": hashlib.sha256(text.encode()).hexdigest()}
    status = next((l[2:] for l in out.splitlines() if l.startswith("s ")), "UNKNOWN")
    res["result"] = status
    if status == "SATISFIABLE":
        model = {int(v) for l in out.splitlines() if l.startswith("v ") for v in l[2:].split() if int(v) > 0}
        res["columns"] = [sum(1 << k for k, var in enumerate(col) if var in model) for col in x[1:]]
    if status == "UNSATISFIABLE" and proof:
        res["proof_MB"] = round(prf.stat().st_size / 2 ** 20, 1)
        res["proof_sha256"] = hashlib.sha256(prf.read_bytes()).hexdigest()
        t0 = time.time()
        cmd = [DRAT_TRIM, str(path), str(prf), "-t", "50000"]
        check = subprocess.run(cmd, capture_output=True, text=True).stdout
        res["drat_trim"] = next((l for l in check.splitlines() if l.startswith("s ")), "s NO ANSWER")
        res["check_s"] = round(time.time() - t0, 1)
    prf.unlink(missing_ok=True)
    path.unlink(missing_ok=True)
    return res


def run_case(m, t, case, order, timeout=None, log=True):
    G = group_c_basis(m)
    orbs = ordered_orbits(m, G, order)
    cnf, x = encode(m, t, case, orbs)
    res = solve(cnf, x, f"gf{2 ** m}_t{t}_c{case}_{order}", timeout=timeout)
    if "columns" in res:
        res["valid_decomposition"] = tensor_identity([orbs[case][0]] + res["columns"], m)
        res["columns"] = [orbs[case][0]] + res["columns"]
    entry = {"m": m, "t": t, "case": case, "order": order, "rep": orbs[case][0], **res}
    if log:
        with open(LOG, "a") as f:
            f.write(json.dumps(entry) + "\n")
    print(json.dumps({k: v for k, v in entry.items() if k != "columns"}), flush=True)
    return entry


if __name__ == "__main__":
    # usage: python sat_gf8.py M T CASE[,CASE...] ORDER [TIMEOUT_S]
    m, t, cases, order = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
    timeout = int(sys.argv[5]) if len(sys.argv) > 5 else None
    for c in map(int, cases.split(",")):
        run_case(m, t, c, order, timeout)
