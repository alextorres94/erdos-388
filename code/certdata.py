#!/usr/bin/env python3
"""Runge data and rigorous tail bounds for P_k(x)+1 = square, k even.
X = 2x+k-1, F(X) = prod_{i=1}^{m}(X^2-(2i-1)^2) + 4^m, m = k/2.
P_k(x)+1 = w^2  <=>  F(X) = (2^m w)^2.
Output: parameters for the l-loop and a proof that, for real X >= X1,
   R_lo(X) < sqrt(F(X)) < R_hi(X).
"""
import sys, math, json
from fractions import Fraction as Fr

def polymul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r
def polyadd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def F_poly(k):
    m=k//2; p=[1]
    for i in range(1,m+1): p=polymul(p,[-(2*i-1)**2,0,1])
    p[0]+=4**m
    return p   # low -> high
def sqrt_series(p, nterms):
    d=len(p)-1; m=d//2
    P=[Fr(p[d-i]) for i in range(d+1)]
    c=[Fr(1)]
    for n in range(1,nterms):
        s=(P[n] if n<len(P) else 0)
        for i in range(1,n): s-=c[i]*c[n-i]
        c.append(s/2)
    return m,c   # sqrt(F) = sum_i c_i X^{m-i}

def laurent_to_poly(terms, shift):
    """terms: dict exponent->coeff; return coefficients (low->high) of X^shift * sum."""
    lo=min(terms); assert lo+shift>=0
    hi=max(terms)+shift
    out=[Fr(0)]*(hi+1)
    for e,v in terms.items(): out[e+shift]+=v
    return out
def lsq(terms):
    out={}
    for e1,v1 in terms.items():
        for e2,v2 in terms.items():
            out[e1+e2]=out.get(e1+e2,0)+v1*v2
    return out

def fujiwara_ok(poly, X1):
    """poly low->high (Fractions). Return (bound B, True) if every complex root has |z| <= B < X1,
    checked exactly: B = 2*beta with beta integer, beta^i*|a_n| >= |a_{n-i}| for all i>=1."""
    while poly and poly[-1]==0: poly=poly[:-1]
    n=len(poly)-1; an=abs(poly[n])
    est=max((float(abs(poly[n-i])/an))**(1.0/i) for i in range(1,n+1) if poly[n-i]!=0)
    beta=int(est)+1
    for i in range(1,n+1):
        assert Fr(beta)**i*an >= abs(poly[n-i]), (i,beta)
    return 2*beta, 2*beta < X1

def build(k, X1):
    p=F_poly(k); m,c=sqrt_series(p,k+12)
    Q={m-i:c[i] for i in range(m+1) if c[i]!=0}
    D=1
    for v in Q.values(): D=D*v.denominator//math.gcd(D,v.denominator)
    assert D & (D-1)==0
    tail=[(m-i,c[i]) for i in range(m+1,k+12) if c[i]!=0]
    Fd={i:Fr(a) for i,a in enumerate(p) if a}
    out={'k':k,'m':m,'D':D,'X1':X1}
    if m%2==1:
        (e1,r),(e3,s),(e5,t)=tail[:3]; assert (e1,e3,e5)==(-1,-3,-5)
        assert r<0 and s<0 and t<0
        Rhi=dict(Q); Rhi[-1]=r; Rhi[-3]=s
        Rlo=dict(Rhi); Rlo[-5]=2*t
        Dr=D*r; a,b=Dr.numerator,Dr.denominator
        Mq=b*D*(-s); epsq=2*b*D*(-t)/Fr(X1)**2
        out.update(r=str(r),s=str(s),t=str(t),a=a,b=b)
    else:
        (e2,cc),(e4,c2)=tail[:2]; assert (e2,e4)==(-2,-4)
        assert cc<0 and c2<0 and D==1
        Rhi=dict(Q); Rhi[-2]=cc
        Rlo=dict(Rhi); Rlo[-4]=2*c2
        a,b=0,1
        Mq=-cc; epsq=2*(-c2)/Fr(X1)**2
        out.update(c=str(cc),c2=str(c2),a=0,b=1)
    # rigorous checks:  F < Rhi^2  and  Rlo^2 < F  and Rlo > 0, for real X >= X1
    sh_hi=-min(lsq(Rhi)); sh_lo=-min(lsq(Rlo))
    def diff(A,B,sh):
        d=dict(A)
        for e,v in B.items(): d[e]=d.get(e,0)-v
        d={e:v for e,v in d.items() if v!=0}
        return laurent_to_poly(d, sh)
    Gup=diff(lsq(Rhi),Fd,sh_hi)     # X^sh*(Rhi^2-F) > 0
    Glo=diff(Fd,lsq(Rlo),sh_lo)     # X^sh*(F-Rlo^2) > 0
    Pos=laurent_to_poly(Rlo,-min(Rlo))
    res={}
    for name,g in (('Gup',Gup),('Glo',Glo),('Rlo',Pos)):
        while g[-1]==0: g=g[:-1]
        assert g[-1]>0, name
        B,ok=fujiwara_ok(g,X1); assert ok,(name,B)
        res[name]=(len(g)-1,B)
    out['rootbounds']=res
    Mden=Mq.denominator; Mnum=Mq.numerator
    eps_scaled=math.ceil(epsq*Mden)   # need l*X^2*Mden - Mnum in (0, eps*Mden)
    out.update(Mnum=Mnum,Mden=Mden,eps_scaled=eps_scaled,amodb=a%b,
               lmax=int((Mq+epsq)/Fr(X1)**2)+1)
    return out

if __name__=='__main__':
    k=int(sys.argv[1]); X1=int(sys.argv[2])
    o=build(k,X1)
    print(json.dumps(o))
