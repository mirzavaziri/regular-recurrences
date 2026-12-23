"""Theorem 3.4 (r=3): exact check of the relations R1, R2 for random G, and
the dimension of K[a,b]/R modulo a prime (equals k^2) together with the rank of
the classes of A_n,...,A_{n-k^2}.  Usage: python3 r3_relations.py"""
from fractions import Fraction as F
from math import factorial as f
import random
random.seed(1)
def t(k,a,b,c): return F((-1)**b*f(3*a+b)**(k-1),f(a)**k*6**(a*k)*2**b*f(b)*3**c*f(c))
def S(k,n,g): return sum(t(k,a,b,n-a-b)*g(a,b,n-a-b) for a in range(n+1) for b in range(n+1-a))
E=lambda k,a,b: sum((3*a+b)**i*(3*a)**(k-1-i) for i in range(k))
def r1(k,G): return lambda a,b,c:3*c*(3*a+b+1)**(k-1)*G(a,b)+2*b*G(a,b-1)
def r4(k,G): return lambda a,b,c:2*b*(3*a+b+1)**(k-1)*G(a,b-1)+2**k*(3*a+b)*G(a-1,b)+3*2**(k-1)*c*E(k,a,b+1)*G(a-1,b+1)
for k in range(2,7):
  for _ in range(6):
    C={(i,j):random.randint(-9,9) for i in range(4) for j in range(4)}
    G=lambda a,b:sum(v*a**i*b**j for (i,j),v in C.items())
    for n in range(0,9):
      assert S(k,n,r1(k,G))==0 and S(k,n,r4(k,G))==0
print("relations exact ok")
P=2**31-1
def add(p,q,s=1):
    r=dict(p)
    for m,v in q.items(): r[m]=(r.get(m,0)+s*v)%P
    return r
def mul(p,q):
    r={}
    for (i,j),v in p.items():
        for (x,y),w in q.items(): r[i+x,j+y]=(r.get((i+x,j+y),0)+v*w)%P
    return r
def pw(p,e):
    r={(0,0):1}
    for _ in range(e): r=mul(r,p)
    return r
def lin(a,b,c): return {(1,0):a%P,(0,1):b%P,(0,0):c%P}
def scal(p,s): return {m:v*s%P for m,v in p.items()}
for k in range(2,7):
    D=k*k; n=random.randrange(P); c=lin(-1,-1,n)
    M=[(d-j,j) for d in range(D,-1,-1) for j in range(d+1)]; ix={m:i for i,m in enumerate(M)}
    piv={}
    def red(p,ins):
        v=[0]*len(M)
        for m,x in p.items(): v[ix[m]]=x%P
        for i in range(len(M)):
            if v[i] and i in piv:
                q=v[i];w=piv[i]
                v=[(x-q*y)%P for x,y in zip(v,w)]
            elif v[i] and ins:
                iv=pow(v[i],-1,P);piv[i]=[x*iv%P for x in v];return None
        return v
    m1=pw(lin(3,1,1),k-1)
    E1={}
    for i in range(k): E1=add(E1,mul(pw(lin(3,1,1),i),pw(lin(3,0,0),k-1-i)))
    c1=scal(mul(c,m1),3); c2=scal(mul(lin(0,1,0),m1),2); c3=scal(mul(c,E1),3*2**(k-1))
    A=lambda i,s:pw(lin(1,0,s),i); B=lambda j,s:pw(lin(0,1,s),j)
    for i in range(D-k+1):
        for j in range(D-k+1-i):
            red(add(mul(c1,mul(A(i,0),B(j,0))),scal(mul(lin(0,1,0),mul(A(i,0),B(j,-1))),2)),1)
            red(add(add(mul(c2,mul(A(i,0),B(j,-1))),scal(mul(lin(3,1,0),mul(A(i,-1),B(j,0))),2**k)),mul(c3,mul(A(i,-1),B(j,1)))),1)
    dim=len(M)-len(piv)
    p={(0,0):1};vec=[]
    for j in range(D+1):
        vec.append(red(p,0)); p=scal(mul(p,lin(-1,-1,n-j)),3) if j<D else p
    ech=[];rk=0
    for v in vec:
        for q,w in ech:
            if v[q]: 
                s=v[q];v=[(x-s*y)%P for x,y in zip(v,w)]
        q=next((i for i,x in enumerate(v) if x),None)
        if q is None: continue
        iv=pow(v[q],-1,P);ech.append((q,[x*iv%P for x in v]));rk+=1
    print("k",k,"dimV",dim,"k^2",k*k,"rank of A_n..A_{n-k^2}",rk,flush=True)
