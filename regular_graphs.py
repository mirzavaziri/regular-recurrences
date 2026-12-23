"""Section 2: checks the relations L(R_j G)=0 by counting d-regular graphs, and
computes dim V and dim V_even modulo a prime (t specialized) for d=3..9,
compared with the formula N(d).  Usage: python3 regular_graphs.py"""
import numpy as np, sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from collections import defaultdict
P=1048573
eps=lambda k:1 if k%2 else -1
cc=lambda k:0 if k%2 else (-1)**(k//2)
def parts(n,m):
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def h(j):
    o={}
    for l in parts(j,j):
        z=1
        for k in set(l):
            c=l.count(k); z*=k**c
            for i in range(1,c+1): z*=i
        o[l]=F(1,z)
    return o
@lru_cache(None)
def L(l):   # <F,p_l>, from L(p_k X)=L(eps k dX/dp_k + c_k X)
    if not l: return 1
    k=l[0];X=l[1:];r=cc(k)*L(X)
    m=X.count(k)
    if m: r+=eps(k)*k*m*L(X[1:])
    return r
def mulp(a,b):
    r=defaultdict(F)
    for x,u in a.items():
        for y,v in b.items(): r[tuple(sorted(x+y,reverse=True))]+=u*v
    return r
for d,ns in [(2,[3,4,5,6]),(3,[4,6]),(4,[5,6,7]),(5,[6])]:
    H=h(d);p={():F(1)};out=[]
    for n in range(1,max(ns)+1):
        p=mulp(p,H)
        if n in ns: out.append((n,str(sum(v*L(x) for x,v in p.items()))))
    print("d",d,"d-regular graph counts",out,flush=True)
def dims(d,extra=0):
    m=(d-1)//2 if d%2 else d//2
    D=(m*m if d%2 else m*(m-1))+extra
    t=123457
    mons=[l for w in range(D,-1,-1) for l in parts(w,d-1)]
    ix={l:i for i,l in enumerate(mons)};N=len(mons)
    rows=[]
    hs={j:[(l,v.numerator*pow(v.denominator,-1,P)%P) for l,v in h(j).items()] for j in range(1,d)}
    for k in range(1,d):
        W=D-max(k,d-k)
        for w in range(W+1):
            for G in parts(w,d-1):
                r=defaultdict(int)
                r[tuple(sorted(G+(k,),reverse=True))]+=1
                r[G]-=cc(k)
                for l,v in hs[d-k]: r[tuple(sorted(G+l,reverse=True))]-=eps(k)*t*v
                c=G.count(k)
                if c:
                    g=list(G);g.remove(k);r[tuple(g)]-=eps(k)*k*c
                rows.append({ix[x]:v%P for x,v in r.items() if v%P})
    # split rows by parity if d even (all relations are parity-homogeneous)
    def rank(rows,cols):
        # sparse-ish echelon using dense pivot rows
        cm={c:i for i,c in enumerate(cols)};n=len(cols)
        B=np.zeros((len(rows),n),dtype=np.int64)
        for i,r in enumerate(rows):
            for c,v in r.items(): B[i,cm[c]]=v
        rk=0
        for c in range(n):
            nz=np.nonzero(B[rk:,c])[0]
            if len(nz)==0: continue
            q=rk+nz[0]
            if q!=rk: B[[rk,q]]=B[[q,rk]]
            B[rk]=B[rk]*pow(int(B[rk,c]),-1,P)%P
            idx=rk+nz; idx=idx[idx>rk]; idx=idx[B[idx,c]!=0]
            if len(idx): B[idx,c:]=(B[idx,c:]-np.outer(B[idx,c],B[rk,c:]))%P
            rk+=1
            if rk==len(rows): break
        return rk
    if d%2: return N-rank(rows,range(N)),None
    par=[sum(l)%2 for l in mons];res=[]
    for e in (0,1):
        cols=[i for i in range(N) if par[i]==e];rr=[r for r in rows if r and par[next(iter(r))]==e]
        res.append(len(cols)-rank(rr,cols))
    return sum(res),res[0]
for d in range(3,10):
    m=(d-1)//2 if d%2 else d//2
    pred=comb(d-1,m) if d%2 else (comb(2*m-1,m),(comb(2*m-1,m)+comb(m-1,m//2))//2)
    print("d",d,"dimV, even part",dims(d,2 if d<8 else 0),"formula",pred,flush=True)
