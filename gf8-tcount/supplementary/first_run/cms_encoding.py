"""First (uncertified) run of the GF(8) lower bound, kept as supporting evidence; the proof in the paper relies on
the certified re-run (scripts/06-08). Encoding solved with CryptoMiniSat 5 (native XORs), cube tree = tcount.cubes.kids
(identical to the split used in that run). This file: the encoding, and a re-solve of random logged leaves.
usage: python supplementary/first_run/cms_encoding.py K [SEED]"""
import itertools, os, random, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from pycryptosat import Solver
from tcount.group import ORBS
from tcount.cubes import S as Sfun
N = 9; ROWORDER = [8, 7, 6, 5, 4, 3, 2, 1, 0]
S = {t: Sfun(*t) if len(set(t)) == 3 else 0 for t in itertools.combinations_with_replacement(range(N), 3)}
def build(case,r,fixed,timeout):
    s=Solver(threads=1,time_limit=timeout); nv=[0]
    def new(): nv[0]+=1; return nv[0]
    Y=[[new() for j in range(r)] for a in range(N)]
    P={}
    for a,b in itertools.combinations(range(N),2):
        for j in range(r):
            z=new(); P[(a,b,j)]=z
            s.add_clause([-z,Y[a][j]]); s.add_clause([-z,Y[b][j]]); s.add_clause([z,-Y[a][j],-Y[b][j]])
    for t,val in S.items():
        a,b,c=t
        if a==b==c: lits=[Y[a][j] for j in range(r)]
        elif a==b or b==c:
            u,v=(a,c) if a==b else (a,b); lits=[P[(u,v,j)] for j in range(r)]
        else:
            lits=[]
            for j in range(r):
                w=new(); s.add_clause([-w,P[(a,b,j)]]); s.add_clause([-w,Y[c][j]]); s.add_clause([w,-P[(a,b,j)],-Y[c][j]]); lits.append(w)
        s.add_xor_clause(lits,bool(val))
    # strict lex increasing columns (MSB row 8)
    for j in range(r-1):
        A=[Y[a][j] for a in ROWORDER]; B=[Y[a][j+1] for a in ROWORDER]; eq=None
        for k in range(N):
            cl=[-A[k],B[k]] if eq is None else [-eq,-A[k],B[k]]; s.add_clause(cl)
            e=new()
            if eq is not None: s.add_clause([-e,eq])
            s.add_clause([-e,-A[k],B[k]]); s.add_clause([-e,A[k],-B[k]])
            base=[] if eq is None else [-eq]
            s.add_clause(base+[e,A[k],B[k]]); s.add_clause(base+[e,-A[k],-B[k]]); eq=e
        s.add_clause([-eq])
    # columns 1.. nonzero
    for j in range(1,r): s.add_clause([Y[a][j] for a in range(N)])
    # symmetry case
    for o in ORBS[:case]:
        for p in o:
            for j in range(r): s.add_clause([(-Y[a][j] if (p>>a)&1 else Y[a][j]) for a in range(N)])
    rep=ORBS[case][0]; eqs=[]
    for j in range(r):
        e=new(); eqs.append(e)
        for a in range(N): s.add_clause([-e, Y[a][j] if (rep>>a)&1 else -Y[a][j]])
    s.add_clause(eqs)
    # fixed rows
    for row,pat in fixed:
        for j,b in enumerate(pat): s.add_clause([Y[row][j] if b else -Y[row][j]])
    return s,Y
if __name__ == '__main__':
    import lzma
    from tcount import cubes as C
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 10; rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    here = os.path.dirname(os.path.abspath(__file__))
    st = {}
    for l in lzma.open(os.path.join(here, 'cms_r_le26.txt.xz'), 'rt'):
        i, s = l.split(); st[i] = s
    leaves = []
    for r in (16, 18, 20, 22, 24, 26):
        for case in range(5):
            stack = [b for a in C.kids(r, []) for b in C.kids(r, a)]
            while stack:
                f = stack.pop(); s = st.get(C.cid(case, r, f), '')
                if 'UNSAT' in s: leaves.append((case, r, f))
                elif s == 'TIMEOUT': stack.extend(C.kids(r, f))
    ok = True
    for case, r, f in rng.sample(leaves, K):
        s, Y = build(case, r, f, 3600); t = time.time(); sat, _ = s.solve()
        print(f'r={r} case={case} depth={len(f)}: {"UNSAT" if sat is False else sat} ({time.time()-t:.1f}s)', flush=True); ok &= sat is False
    print('ALL OK' if ok else 'FAILED')
