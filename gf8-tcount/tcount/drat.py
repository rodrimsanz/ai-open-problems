"""Solve a CNF with CaDiCaL 1.5.3 (python-sat), write its DRAT proof and check the proof with drat-trim.

The verdict 'UNSAT-VERIFIED' is given only when drat-trim, run on the CNF file and the proof file written
here, prints exactly one status line and it is 's VERIFIED'.
"""
import hashlib
import os
import shutil
import subprocess
import time
from pysat.solvers import Solver
from .encode import dimacs


def drat_trim_path():
    """Path of the drat-trim binary ($DRAT_TRIM, else drat-trim on the PATH)."""
    p = os.environ.get('DRAT_TRIM', 'drat-trim')
    if shutil.which(p) is None:
        raise FileNotFoundError(f'drat-trim not found at "{p}". Build it (git clone '
                                'https://github.com/marijnheule/drat-trim, see the README) '
                                'and set DRAT_TRIM to the binary.')
    return p


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def check_proof(cnf, proof, timeout=100000):
    """Run drat-trim; return its status lines ('s ...'). Only ['s VERIFIED'] means the proof is correct."""
    cmd = [drat_trim_path(), cnf, proof, '-t', str(timeout)]
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    return [line for line in out.splitlines() if line.startswith('s ')]


def solve_certified(nv, cls, stem, check_timeout=100000, keep=False):
    """Solve; for UNSAT also write and check the proof. Files stem.cnf / stem.drat are deleted unless keep.

    Returns a dict with result = SAT | UNSAT-VERIFIED | UNSAT-NOT-VERIFIED, the SHA-256 of the CNF (and of the
    proof), times in seconds, and the model for SAT."""
    drat_trim_path()                         # fail before a long solve if the checker is missing
    cnf, pf = stem + '.cnf', stem + '.drat'
    with open(cnf, 'wb') as f:
        f.write(dimacs(nv, cls).encode())
    rec = {'vars': nv, 'clauses': len(cls), 'cnf_sha256': sha256(cnf)}
    s = Solver(name='cadical153', bootstrap_with=cls, with_proof=True)
    t = time.time()
    res = s.solve()
    rec['solve_s'] = round(time.time() - t, 1)
    if res:
        rec['model'] = s.get_model()
        s.delete()
        rec['result'] = 'SAT'
        if not keep:
            os.remove(cnf)
        return rec
    with open(pf, 'w') as f:
        for line in s.get_proof():
            f.write(line + '\n')
    s.delete()
    rec['proof_MB'] = round(os.path.getsize(pf) / 1e6)
    rec['proof_sha256'] = sha256(pf)
    t = time.time()
    rec['drat_trim'] = check_proof(cnf, pf, check_timeout)
    rec['check_s'] = round(time.time() - t)
    rec['result'] = 'UNSAT-VERIFIED' if rec['drat_trim'] == ['s VERIFIED'] else 'UNSAT-NOT-VERIFIED'
    if not keep:
        os.remove(cnf)
        os.remove(pf)
    return rec
