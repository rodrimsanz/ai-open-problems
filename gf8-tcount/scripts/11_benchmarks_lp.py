"""Claim (Section 2, 'Arbitrary phase polynomials'): LP lower bounds 19 for barenco_toff_4 and 21 for nc_toff_5.
Independent re-implementation (no project code): tensor from ATQ's published decompositions; radical and complement W
by my own Gaussian elimination; for every nonzero z in span(W): slice S_z, its F2 rank, alternating test,
Lempel minimum L_z (rank, or rank+1 if S_z alternating), raised to the parity z.diag(S_z) = |Y_z| mod 2.
LP over the weight distribution A_1..A_t of the code {(z.y_j)_j : z in span W}; infeasibility is shown by a Farkas
vector found with HiGHS (scipy) and checked in exact rational arithmetic.
"""
import os
from _path import EXT
import sys, math, itertools, numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
def tensor(Y):
    cols={}
    for y in Y:
        k=tuple(int(v) for v in y)
        if any(k): cols[k]=cols.get(k,0)^1
    Yr=np.array([k for k,v in cols.items() if v],dtype=np.int64)
    return np.einsum('ja,jb,jc->abc',Yr,Yr,Yr)%2, len(Yr)
def rank2(rows):
    rows=[r for r in rows if r]; rk=0
    while rows:
        p=max(rows); rows.remove(p); rk+=1; hb=p.bit_length()-1
        rows=[r^p if (r>>hb)&1 else r for r in rows]; rows=[r for r in rows if r]
    return rk
def analyse(S):
    n=S.shape[0]
    # vectors v_a = flattened slice S_a; radical = {z : sum z_a v_a = 0}
    V=[int(''.join(str(int(x)) for x in S[a].ravel()),2) for a in range(n)]
    basis={}; W=[]
    for a in range(n):
        v,c=V[a],1<<a
        while v:
            hb=v.bit_length()-1
            if hb in basis: bv,bc=basis[hb]; v^=bv; c^=bc
            else: basis[hb]=(v,c); W.append(c); break
    # W: combinations whose slices are linearly independent -> z -> S_z injective on span(W)
    k=len(W); Hst={}
    for bits in range(1,1<<k):
        z=0
        for i in range(k):
            if bits>>i&1: z^=W[i]
        Sz=np.zeros((n,n),dtype=np.int64)
        for a in range(n):
            if z>>a&1: Sz^=S[a]
        assert Sz.any()
        rows=[int(''.join(map(str,Sz[b])),2) for b in range(n)]
        rk=rank2(rows); diag=[int(Sz[b,b]) for b in range(n)]
        L=rk if any(diag) else rk+1
        p=sum(diag[b]*(z>>b&1) for b in range(n))%2
        if L%2!=p: L+=1
        Hst[(L,p)]=Hst.get((L,p),0)+1
    return k,Hst
def kraw(n,i,w): return sum((-1)**j*math.comb(w,j)*math.comb(n-w,i-j) for j in range(i+1))
def system(t,Hst):
    ws=range(1,t+1); Eq=[];eq=[];Le=[];le=[]
    for p in (0,1):
        Eq.append([F(int(w%2==p)) for w in ws]); eq.append(F(sum(c for (L,q),c in Hst.items() if q==p)))
        for w0 in range(1,t+2):
            Le.append([F(int(w%2==p and w<w0)) for w in ws]); le.append(F(sum(c for (L,q),c in Hst.items() if q==p and L<w0)))
    for i in range(1,t+1):                                   # MacWilliams: B_i >= 0
        Le.append([F(-kraw(t,i,w),math.comb(t,i)) for w in ws]); le.append(F(1))
    return Eq,eq,Le,le
def infeasible(t,Hst):
    Eq,eq,Le,le=system(t,Hst); m1,m2,nw=len(Eq),len(Le),t
    # find lam (free, |.|<=1), mu>=0 (<=1): lam.Eq + mu.Le >= 0 columnwise, minimise lam.eq + mu.le
    c=[float(x) for x in eq]+[float(x) for x in le]
    A=[[-float(Eq[r][j]) for r in range(m1)]+[-float(Le[r][j]) for r in range(m2)] for j in range(nw)]
    res=linprog(c,A_ub=A,b_ub=[0]*nw,bounds=[(-1,1)]*m1+[(0,1)]*m2,method='highs')
    if res.status!=0 or res.fun>-1e-9: return None
    for den in (10**6,10**8,10**10):
        lam=[F(x).limit_denominator(den) for x in res.x[:m1]]; mu=[max(F(0),F(x).limit_denominator(den)) for x in res.x[m1:]]
        red=[sum(lam[r]*Eq[r][j] for r in range(m1))+sum(mu[r]*Le[r][j] for r in range(m2) if mu[r]) for j in range(nw)]
        obj=sum(lam[r]*eq[r] for r in range(m1))+sum(mu[r]*le[r] for r in range(m2))
        if all(x>=0 for x in red) and obj<0: return obj
    return 'UNCERTIFIED'
if __name__=='__main__':
    d=np.load(sys.argv[1] if len(sys.argv)>1 else os.path.join(EXT,'alphatensor_quantum','benchmarks_no_gadgets.npz')); okall=True
    for name,claim in (('barenco_toff_4',19),('nc_toff_5',21)):
        res=[tensor(Y) for Y in d[name]]; S=res[0][0]
        print(name,'sizes',sorted(set(r[1] for r in res)),'same tensor',all(np.array_equal(S,r[0]) for r in res),'n',S.shape[0],flush=True)
        k,Hst=analyse(S); print('  dim W',k,'(L,parity) histogram',dict(sorted(Hst.items())),flush=True)
        t0=max(L for L,p in Hst)
        print(f'  t < {t0} excluded: some codeword needs weight >= {t0}')
        t=t0
        while True:
            r=infeasible(t,Hst)
            print(f'  t={t}: ' + ('LP feasible (no certificate)' if r is None else f'Farkas certificate, exact objective {r}'),flush=True)
            if r is None or r=='UNCERTIFIED': break
            t+=1
        print(f'  ==> certified lower bound {t if r is None else "?"} (claimed {claim})',flush=True); okall&=(r is None and t==claim)
    print('ALL OK' if okall else 'FAILED')
