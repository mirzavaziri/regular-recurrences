"""Exact formulas for a_k^{(r)}(n): subsets of [n]^k meeting every slice
(x_i = v) in exactly r cells.  Atom formula of Lemma 3.1:
  a = sum_N prod_j gamma_j^{N_j}/N_j!  *  (S_N!)^{k-1} * Phi_N(n)^k,
  gamma_j = (-1)^{j-1}/j,  S_N = rn - sum_j j N_j,
  Phi_N(n) = prod_j N_j! [y^N] P(y)^n,
  P(y) = sum_{mu: |mu|<=r} prod_j y_j^{mu_j}/mu_j! * 1/(r-|mu|)!.
Usage: python3 formulas.py   (prints tables and runs the checks)"""
from fractions import Fraction as F
from math import factorial as f, comb
from itertools import product
import subprocess, sys, os

def slice_poly(r):
    sizes=list(range(2,r+1)); P={}
    def rec(i,mu,mass):
        if i==len(sizes):
            c=F(1,f(r-mass))
            for x in mu: c/=f(x)
            P[tuple(mu)]=P.get(tuple(mu),0)+c; return
        j=sizes[i]; t=0
        while mass+j*t<=r:
            rec(i+1,mu+[t],mass+j*t); t+=1
    rec(0,[],0); return sizes,P

def pmul(A,B):
    C={}
    for a,x in A.items():
        for b,y in B.items():
            e=tuple(u+v for u,v in zip(a,b)); C[e]=C.get(e,0)+x*y
    return C

def a_atoms(k,r,n):
    sizes,P=slice_poly(r)
    Q={tuple(0 for _ in sizes):F(1)}
    for _ in range(n): Q=pmul(Q,P)
    tot=F(0)
    for N,c in Q.items():
        mass=sum(j*x for j,x in zip(sizes,N)); S=r*n-mass
        Phi=c
        for x in N: Phi*=f(x)
        w=F(1)
        for j,x in zip(sizes,N): w*=F((-1)**(j-1),j)**x/f(x)
        tot+=w*f(S)**(k-1)*Phi**k
    assert tot.denominator==1; return int(tot)

def a2(k,n):  # r=2 closed form
    s=sum(F((-1)**j*comb(n,j)**k*f(j)**(k-1)*f(2*(n-j))**(k-1),2**j*2**(k*(n-j))) for j in range(n+1))
    return int(s)

def a3(k,n):  # r=3 closed form
    s=F(0)
    for a in range(n+1):
        for b in range(n+1-a):
            c=n-a-b
            s+=F((-1)**b*f(3*a+b)**(k-1),f(a)**k*6**(a*k)*2**b*f(b)*3**c*f(c))
    s*=f(n)**k; return int(s)

def brute(k,r,n):
    exe=os.path.join(os.path.dirname(os.path.abspath(__file__)),'brute')
    out=subprocess.run([exe,str(k),str(r),str(n)],capture_output=True,text=True).stdout
    return int(out.split()[-1])

if __name__=="__main__":
    # closed forms vs atom formula
    for k in range(2,6):
        for n in range(8):
            assert a2(k,n)==a_atoms(k,2,n) and a3(k,n)==a_atoms(k,3,n)
    print("closed forms for r=2,3 agree with the atom formula")
    # brute force
    cases=[(2,2,4),(2,3,5),(2,4,6),(3,2,3),(3,2,4),(3,3,3),(3,4,2),(3,4,3),(4,2,3),(4,3,2),(4,4,2),(5,2,2),(5,3,2)]
    for k,r,n in cases:
        b=brute(k,r,n); a=a_atoms(k,r,n); print(f"brute k={k} r={r} n={n}: {b}  formula: {a}"); assert a==b
    for k in (2,3,4):
        for r in (2,3,4):
            print(f"k={k} r={r}:",[a_atoms(k,r,n) for n in range(7 if k<4 else 6)])
    # r=2: full-history identity and the short recurrence
    for k in range(2,7):
        for n in range(14):
            lhs=F(f(2*n)**(k-1),2**(n*k))
            rhs=sum(F(comb(n,j)**k*f(j)**(k-1)*a2(k,n-j),2**j) for j in range(n+1))
            assert lhs==rhs
    A=lambda m:F(a2(3,m),f(m)**3) if m>=0 else 0
    for n in range(1,25): assert 2*n*A(n)==4*n*(n-1)*A(n-1)+4*(n-1)*A(n-2)+A(n-3)
    print("r=2 identities verified; k=3 recurrence 2n A_n = 4n(n-1)A_{n-1}+4(n-1)A_{n-2}+A_{n-3} verified")
