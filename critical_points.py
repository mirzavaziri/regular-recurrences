"""Heuristic count of critical points for r=4 (Section 4, final remark).
For each k and each l=0..k (number of directions on the second root) it prints
(degree, number of distinct roots) of the eliminated univariate polynomial,
computed modulo the prime p with n specialized to 271828.
Usage: python3 critical_points.py [k ...]     (default k = 2 3 4 5; k = 6 is slow)
"""
import sympy as S, sys
from sympy import GF, Poly, Rational as Q
t,s,w=S.symbols('t s w'); p=1000003
n=S.Integer(271828)
tp=-(1+t)/(1+3*t); r2=-(1+3*t)**2/Q(2)
def cnt(k,l):
    R=S.cancel(-2**(k-1)*t**(k-l)*tp**l/(t*(1+t))**(k-1))
    N,D=S.fraction(S.together(R))
    C=s**k*r2**l
    P3=S.expand(6*2**l*(w**(k-1)*s*(1+3*t)/6+C/3-w**(k-2)))
    P4=S.expand(24*2**l*(w**(2*k-2)*s*(Q(1,24)+t/4+t**2/8)+C*w**(k-1)/3-C/4-n*w**(2*k-4)))
    F=Poly(P3,w,t,s,modulus=p).resultant(Poly(P4,w,t,s,modulus=p))
    F=Poly(F.as_expr(),s,t,modulus=p)
    G=F.resultant(Poly(D*s**(k-1)-N,s,t,modulus=p))
    G=Poly(G.as_expr(),t,modulus=p)
    for f in (t,1+t,1+3*t):
        f=Poly(f,t,modulus=p)
        while True:
            q,r=G.div(f)
            if not r.is_zero: break
            G=q
    sq=Poly(G.quo(G.gcd(G.diff())).as_expr(),t,modulus=p).degree()
    return G.degree(),sq
KS=[int(x) for x in sys.argv[1:]] or [2,3,4,5]
for k in KS:
    d=[]
    for l in range(k+1): d.append(cnt(k,l)); print(k,l,d[-1],flush=True)
    print("k",k,"half sum",sum(x[1] for x in d)/2,"weighted",sum(S.binomial(k,i)*x[1] for i,x in enumerate(d))/2,flush=True)
