"""Quick check of everything that is cheap: about 40 s on one core.

Runs the fast claim scripts, regenerates the 16 published CNF files of the GF(8) search and compares their
SHA-256, and, if drat-trim is found, proves two small GF(8) instances again with checked DRAT proofs (r = 22
and r = 24 in case 3; r = 24 covers the sizes 23 and 24). Each line starts with OK, FAILED or SKIPPED.

Not run here (hours): the other 14 large proofs (scripts/06), the 277 139 cubes (scripts/07) and the benchmark
proofs (scripts/12). --all adds scripts/14 (about 3 min) and 5 random cubes of scripts/07 (about 15 s).

usage: python verify.py [--all]
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

FAST = [
    ('01_upper_bounds.py', [], 'the 17-, 29- and 39-term decompositions are valid'),
    ('02_slice_ranks.py', [], 'slice ranks are 2m (m = 2..5)'),
    ('03_delsarte.py', [], 'Delsarte certificates: tau >= 14, 21, ..., 74 (exact)'),
    ('04_mrrw.py', [], 'MRRW: tau >= 8.18 m asymptotically'),
    ('05_symmetry.py', [], 'symmetry group of order 882, five orbits'),
    ('08_gf8_r28_coverage.py', [], 'the r = 28 cubes cover the whole tree'),
    ('09_atq_equivalence.py', [], 'AlphaTensor-Quantum tensor and its 29-term decompositions'),
    ('10_wedderburn_monotonicity.py', [], 'AlphaTensor-Quantum GF(2^m) tensors; monotonicity'),
    ('11_benchmarks_lp.py', [], 'LP bounds 19 and 21 for the two benchmarks'),
    ('13_vartodd_fingerprints.py', [], 'slice-rank fingerprints of the VarTODD inputs'),
]
DRAT = [('06_gf8_full_drat.py', ['22:3', '24:3'], 'two GF(8) instances proved again, DRAT checked')]
EXTRA = [('14_crypto_fields.py', [], 'cryptographic field sizes (exact)'),
         ('07_gf8_r28_cubes.py', ['sample', '5'], '5 random cubes proved again, DRAT checked')]


def run(script, args):
    t = time.time()
    cmd = [sys.executable, os.path.join(ROOT, 'scripts', script)] + args
    p = subprocess.run(cmd, capture_output=True, text=True)
    lines = (p.stdout + p.stderr).strip().splitlines()
    return lines[-1:] == ['ALL OK'] and p.returncode == 0, time.time() - t, lines


def cnf_hashes():
    from tcount.encode import encode, dimacs
    t = time.time()
    ok = True
    for d in map(json.loads, open(os.path.join(ROOT, 'data', 'gf8_full_drat.jsonl'))):
        nv, cls = encode(d['case'], d['r'])
        ok &= hashlib.sha256(dimacs(nv, cls).encode()).hexdigest() == d['cnf_sha256']
    return ok, time.time() - t


def main():
    jobs = FAST + DRAT + (EXTRA if '--all' in sys.argv else [])
    have_drat = shutil.which(os.environ.get('DRAT_TRIM', 'drat-trim')) is not None
    ok_all = True
    t0 = time.time()
    ok, dt = cnf_hashes()
    ok_all &= ok
    print(f'{"OK" if ok else "FAILED":8s} {dt:6.1f} s  the 16 published CNF files are regenerated (SHA-256)',
          flush=True)
    for script, args, what in jobs:
        if script in ('06_gf8_full_drat.py', '07_gf8_r28_cubes.py') and not have_drat:
            print(f'{"SKIPPED":8s} {0:6.1f} s  {what}: drat-trim not found (set DRAT_TRIM)', flush=True)
            continue
        ok, dt, lines = run(script, args)
        ok_all &= ok
        command = ' '.join(['scripts/' + script] + args)
        print(f'{"OK" if ok else "FAILED":8s} {dt:6.1f} s  {what}  [{command}]', flush=True)
        if not ok:
            print('\n'.join('         | ' + line for line in lines[-10:]))
    print(f'total {time.time() - t0:.0f} s')
    print('ALL OK' if ok_all else 'FAILED')
    return 0 if ok_all else 1


if __name__ == '__main__':
    sys.exit(main())
