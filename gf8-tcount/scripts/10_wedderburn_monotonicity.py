"""Claims: (A) footnote of the Section 2 table: the AlphaTensor-Quantum GF(2^m) decompositions, m=4..10 (sizes 39, 59,
77, 104, 123, 161, 196), decompose a tensor that is a trilinear form across the three registers, whose bilinear map has
no zero divisors and an associative Kaplansky isotope; by Wedderburn it is GL-equivalent to GF(2^m) multiplication.
(B) Monotonicity paragraph: for M = m+1, m = 3,4,5, no pair of m-dim subspaces U, V of GF(2^M) has UV avoiding a
nonzero element (m = 2 is printed for comparison: there such pairs exist)."""
import os
from _path import EXT
import sys, itertools, numpy as np
OK=[True]
EXPECT={4:39,5:59,6:77,7:104,8:123,9:161,10:196}
def mat_rank(rows):
    rows=[r for r in rows if r]; k=0
    while rows:
        p=max(rows); rows.remove(p); k+=1; hb=p.bit_length()-1
        rows=[x^p if x>>hb&1 else x for x in rows]; rows=[x for x in rows if x]
    return k
def solve_inv(cols,m):   # cols[i] = image of basis vector i (bitmask); return inverse as list of images
    # Gauss-Jordan on augmented [A | I], A given by columns -> build rows
    A=[[cols[j]>>i&1 for j in range(m)]+[int(i==j) for j in range(m)] for i in range(m)]
    for c in range(m):
        p=next(r for r in range(c,m) if A[r][c]); A[c],A[p]=A[p],A[c]
        for r in range(m):
            if r!=c and A[r][c]: A[r]=[x^y for x,y in zip(A[r],A[c])]
    return [sum(A[i][m+j]<<i for i in range(m)) for j in range(m)]
def apply(cols,x): 
    out=0
    for j,c in enumerate(cols):
        if x>>j&1: out^=c
    return out
def part_A(path):
    d=np.load(path)
    for name in sorted(d.files,key=lambda s:int(s.split('pow')[1].split('_')[0])):
        m=int(name.split('pow')[1].split('_')[0])
        if m<4: continue
        n=3*m; best=None; allok=True
        for Y in d[name]:
            cnt={}
            for y in Y:
                k=tuple(int(v) for v in y)
                if any(k): cnt[k]=cnt.get(k,0)^1
            Yr=np.array([k for k,v in cnt.items() if v],dtype=np.int64); t=len(Yr)
            S=np.einsum('ja,jb,jc->abc',Yr,Yr,Yr)%2
            blk=lambda i:i//m
            nz=np.argwhere(S)
            tri=all(len({blk(a),blk(b),blk(c)})==3 for a,b,c in nz)
            T=S[0:m,m:2*m,2*m:3*m]
            Tb=[[sum(int(T[i,j,k])<<k for k in range(m)) for j in range(m)] for i in range(m)]
            def beta(x,y):
                o=0
                for i in range(m):
                    if x>>i&1:
                        for j in range(m):
                            if y>>j&1: o^=Tb[i][j]
                return o
            nons=all(mat_rank([beta(x,1<<j) for j in range(m)])==m for x in range(1,1<<m))
            e=1
            Re=[beta(1<<i,e) for i in range(m)]; Le=[beta(e,1<<j) for j in range(m)]
            Rei=solve_inv(Re,m); Lei=solve_inv(Le,m)
            o=lambda x,y: beta(apply(Rei,x),apply(Lei,y))
            B=[1<<i for i in range(m)]
            assoc=all(o(o(a,b),c)==o(a,o(b,c)) for a,b,c in itertools.product(B,repeat=3))
            ok=tri and nons and assoc; allok&=ok
            if ok and (best is None or t<best): best=t
        OK[0]&=allok and best==EXPECT[m]
        print(f'(A) {name}: m={m}, {len(d[name])} decompositions, all pass={allok}, best certified size {best}',flush=True)
def gfmul(M):
    poly={3:0b1011,4:0b10011,5:0b100101,6:0b1000011}[M]
    def mul(a,b):
        r=0
        while b:
            if b&1: r^=a
            b>>=1; a<<=1
            if a>>M&1: a^=poly
        return r
    return mul
def part_B():
    for m in (2,3,4,5):
        M=m+1; mul=gfmul(M); N=1<<M
        assert all(any(mul(a,b)==1 for b in range(1,N)) for a in range(1,N))   # it is a field
        hyp=[[x for x in range(1,N) if bin(x&f).count('1')%2==0] for f in range(1,N)]
        bad=0
        for U in hyp:
            for V in hyp:
                P={mul(u,v) for u in U for v in V}
                if len(P)<N-1: bad+=1
        OK[0]&=(bad==0)==(m>=3)
        print(f'(B) m={m} -> M={M}: pairs of hyperplanes (U,V) whose nonzero products miss some nonzero k: {bad} of {len(hyp)**2}',flush=True)
part_A(sys.argv[1] if len(sys.argv)>1 else os.path.join(EXT,'alphatensor_quantum','multiplication_finite_fields_no_gadgets.npz')); part_B()
print('ALL OK' if OK[0] else 'FAILED')
