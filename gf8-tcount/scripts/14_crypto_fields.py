"""Claim (Sec. 2, "Cryptographic field sizes"): tau(m) >= 1300, 1867, 2273, 3296, 4615 for m = 163, 233, 283, 409, 571
(the fields of the NIST binary curves B/K-163 ... B/K-571). Exact integer check of Levenshtein-type Delsarte certificates
stored in data/crypto_field_certificates.json; no floating point, no LP solver. About 2 min on one core (m=571: ~70 s)."""
# EXACT verifier (Python integers only, no floats, no LP solver) for the T-count lower bounds
#   tau(GF(2^m) multiplier) >= n+1
# Uses Theorem (preprint): a decomposition with tau terms gives a binary LINEAR code of length tau,
# dimension k=3m, minimum distance >= d=2m+2. Since a code of length n'<n can be zero-padded to length n,
# it suffices to show that no linear [n, 3m, >=2m+2] code exists.
#
# Delsarte: if f(x)=sum_k f_k K_k(x) with f_0>0, f_k>=0 (k>=1), f(w)<=0 for all integers d<=w<=n,
# then every code C of length n and min distance >=d satisfies |C| <= f(0)/f_0.
# Proof: |C| B_k = sum_w A_w K_k(w) >= 0 (MacWilliams), so |C| f_0 <= sum_k f_k sum_w A_w K_k(w) = sum_w A_w f(w) <= f(0).
#
# Certificate polynomial (Levenshtein / MRRW form), parameters t and rational a=p/q:
#   f(x) = A(x) B(x),  A(x)=K_{t+1}(x)K_t(a)-K_t(x)K_{t+1}(a),  B(x)=sum_{i<=t} K_i(x)K_i(a)/C(n,i).
# This script does NOT rely on Christoffel-Darboux or on any positivity lemma: it evaluates f at every
# integer x in [0,n] and computes every Krawtchouk coefficient f_0..f_{2t+1} (deg f = 2t+1) by orthogonality,
#   f_k = sum_x C(n,x) f(x) K_k(x) / (2^n C(n,k)),
# then checks the three Delsarte conditions and f(0)/f_0 < 2^{3m}, all exactly.
# K_k(x) for integer x is computed by the recurrence (k+1)K_{k+1} = (n-2x)K_k - (n-k+1)K_{k-1},
# which is cross-checked against the definition K_k(x)=sum_j (-1)^j C(x,j)C(n-x,k-j) at random points.
import json, math, sys, random, time
from math import comb
def kraw_def(n,k,x): return sum((-1)**j*comb(x,j)*comb(n-x,k-j) for j in range(k+1))
def kraw_rows(n,kmax,xs):
    # yields (k, [K_k(x) for x in xs]) for k=0..kmax, exact integers
    prev=[1]*len(xs); yield 0,prev
    if kmax==0: return
    cur=[n-2*x for x in xs]; yield 1,cur
    for k in range(1,kmax):
        nxt=[((n-2*x)*c-(n-k+1)*p)//(k+1) for x,c,p in zip(xs,cur,prev)]
        # exactness of the division is guaranteed (K_k(x) integer); assert on a sample
        prev,cur=cur,nxt; yield k+1,cur
def verify(m,n,t,p,q,full=True,log=print):
    T0=time.time(); k=3*m; d=2*m+2
    assert 0<q and p<q*d, "need a<d"
    # u_i = i! q^i K_i(a)  (integers)
    u=[1,n*q-2*p]
    for i in range(1,t+1): u.append((n*q-2*p)*u[i]-(n-i+1)*i*q*q*u[i-1])
    signs_ok=all(x>0 for x in u[:t+1]) and u[t+1]<0
    log(f"  m={m} n={n} d={d} t={t} a={p}/{q}: K_i(a)>0 for i<=t and K_(t+1)(a)<0: {signs_ok}")
    assert signs_ok
    # cross-check recurrence vs definition at random integer points
    rnd=random.Random(1)
    for _ in range(20):
        x=rnd.randrange(0,n+1); kk=rnd.randrange(0,min(t+2,40))
        row=dict(kraw_rows(n,kk,[x]))[kk][0]; assert row==kraw_def(n,kk,x)
    # scaled A'=(t+1)! q^(t+1) A,  B'=(n!/(n-t)!) q^t B  (positive scalings)
    ca1=(t+1)*q*u[t]; ca0=-u[t+1]          # A' = ca1*K_{t+1}(x) + ca0*K_t(x), both >0
    fall=[1]*(t+1)                          # (n-i)!/(n-t)!
    for i in range(t-1,-1,-1): fall[i]=fall[i+1]*(n-i)
    cb=[u[i]*fall[i]*q**(t-i) for i in range(t+1)]   # B' = sum cb_i K_i(x), all >0
    xs=list(range(n+1)); Bv=[0]*(n+1); Kt=Kt1=None
    for kk,row in kraw_rows(n,t+1,xs):
        if kk<=t:
            c=cb[kk]; Bv=[b+c*r for b,r in zip(Bv,row)]
        if kk==t: Kt=row
        if kk==t+1: Kt1=row
    fv=[(ca1*a1+ca0*a0)*b for a1,a0,b in zip(Kt1,Kt,Bv)]
    neg_ok=all(fv[w]<=0 for w in range(d,n+1))
    log(f"  f(w)<=0 for all integers {d}<=w<={n}: {neg_ok}")
    assert neg_ok
    wts=[comb(n,x)*fv[x] for x in xs]
    F0=sum(wts)   # = 2^n f'_0
    assert F0>0
    coef_ok=True; nneg=0
    if full:
        for kk,row in kraw_rows(n,2*t+1,xs):
            if kk==0: continue
            s=sum(w*r for w,r in zip(wts,row))
            if s<0: coef_ok=False; nneg+=1
        log(f"  Krawtchouk coefficients f_1..f_{2*t+1} all >= 0: {coef_ok}")
        assert coef_ok
    # bound |C| <= f(0)/f_0 = fv[0]*2^n/F0 ; need < 2^k
    bound_ok = fv[0]*2**n < 2**k*F0
    # log2 of the bound (for display only)
    lb=(fv[0].bit_length()+n-F0.bit_length())
    log(f"  f(0)/f_0 < 2^{k}: {bound_ok}  (log2 bound ~ {lb}); time {time.time()-T0:.1f}s")
    assert bound_ok
    return True
if __name__=="__main__":
    import os
    from _path import DATA
    C=json.load(open(os.path.join(DATA,'crypto_field_certificates.json')))
    expected={163:1300,233:1867,283:2273,409:3296,571:4615}
    ok=True
    for c in C:
        print(f"m={c['m']}: claim tau >= {c['n']+1}",flush=True)
        try:
            verify(c['m'],c['n'],c['t'],c['p'],c['q'],log=lambda s:print(s,flush=True))
            print(f"  VERIFIED: no linear [{c['n']},{3*c['m']},>={2*c['m']+2}] code => tau(GF(2^{c['m']})) >= {c['n']+1}",flush=True)
        except AssertionError as e:
            print("  FAILED",e); ok=False
        ok = ok and expected.get(c['m'])==c['n']+1
    ok = ok and sorted(c['m'] for c in C)==sorted(expected)
    print('ALL OK' if ok else 'FAILED')
