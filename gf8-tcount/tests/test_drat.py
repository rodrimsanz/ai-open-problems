"""The DRAT check: a real proof is verified, a wrong proof is rejected, a SAT answer has a valid model."""
import os
import shutil
import pytest
from tcount.drat import solve_certified, check_proof, drat_trim_path
from tcount.encode import encode, decode, dimacs
from tcount.field import cubic, sig_ok

HAVE = shutil.which(os.environ.get('DRAT_TRIM', 'drat-trim')) is not None
need = pytest.mark.skipif(not HAVE, reason='drat-trim not found (set DRAT_TRIM)')


@need
def test_unsat_is_verified(tmp_path):
    nv, cls = encode(0, 16, m=2)                  # GF(4) has no decomposition with <= 16 terms
    rec = solve_certified(nv, cls, str(tmp_path / 'gf4_r16'))
    assert rec['result'] == 'UNSAT-VERIFIED' and rec['drat_trim'] == ['s VERIFIED']


@need
def test_wrong_proof_is_rejected(tmp_path):
    nv, cls = encode(0, 16, m=2)
    cnf, proof = tmp_path / 'a.cnf', tmp_path / 'a.drat'
    cnf.write_text(dimacs(nv, cls))
    proof.write_text('0\n')                       # only the empty clause, which is not implied by propagation
    assert check_proof(str(cnf), str(proof)) != ['s VERIFIED']
    small = tmp_path / 'b.cnf'
    small.write_text('p cnf 2 2\n1 2 0\n-1 2 0\n')  # satisfiable formula: no proof can be verified
    proof.write_text('2 0\n0\n')
    assert check_proof(str(small), str(proof)) != ['s VERIFIED']


@need
def test_sat_gives_a_model(tmp_path):
    nv, cls = encode(0, 17, m=2)
    rec = solve_certified(nv, cls, str(tmp_path / 'gf4_r17'))
    assert rec['result'] == 'SAT'
    cols = [c for c in decode(rec['model'], 6, 17) if c]
    assert len(cols) == 17 and sig_ok(6, cubic(2), cols)


def test_missing_checker_is_reported(monkeypatch):
    monkeypatch.setenv('DRAT_TRIM', '/nonexistent/drat-trim')
    with pytest.raises(FileNotFoundError):
        drat_trim_path()
