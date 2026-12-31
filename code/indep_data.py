#!/usr/bin/env python3
"""Independent recomputation of the Runge data and of the sign conditions.
 - Q via polynomial long-division square root (not the series recursion),
 - r,s,t (or c,c2) from the Laurent expansion of S/(2Q) with S = F - Q^2,
   valid because sqrt(F) - Q - S/(2Q) = -S^2/(2Q(sqrt F+Q)^2) = O(X^{2(m-1)-3m}) = O(X^{-m-2}),
 - positivity of X^a (R_hi^2 - F), X^b (F - R_lo^2), X^c R_lo for X >= X1 via Taylor shift:
   all coefficients of G(X1 + y) are > 0  ==> G(X) > 0 for every real X >= X1.
usage: indep_data.py k X1   -> prints JSON with Mnum, Mden, b, amodb, eps_scaled (for comparison)"""
import sys, json, math
from fractions import Fraction as Fr
k=int(sys.argv[1]); X1=int(sys.argv[2]); m=k//2
# F as dict exponent->int, built from the product over the k linear factors
F=[1]
for j in range(k):                       # (X - (k-1) + 2j)
    a=-(k-1)+2*j; F=[ (F[i-1] if i>0 else 0) + a*(F[i] if i<len(F) else 0) for i in range(len(F)+1)]
F[0]+=2**k
assert len(F)==k+1 and F[-1]==1
def ev(p,x): return sum(c*x**i for i,c in enumerate(p))
# polynomial sqrt by long division: Q = X^m + q_{m-1}X^{m-1}+...+q_0
Q=[Fr(0)]*(m+1); Q[m]=Fr(1)
for d in range(m-1,-1,-1):
    # coefficient of X^{m+d} in Q^2 must match F
    s=sum(Q[i]*Q[m+d-i] for i in range(d+1,m+1) if 0<=m+d-i<=m)
    # Q^2 coeff at X^{m+d} = 2*Q[m]*Q[d] + (terms with both indices > d)
    s2=sum(Q[i]*Q[m+d-i] for i in range(d+1,m+1) if d+1<=m+d-i<=m)
    Q[d]=(Fr(F[m+d])-s2)/2
Q2=[Fr(0)]*(2*m+1)
for i in range(m+1):
    for j in range(m+1): Q2[i+j]+=Q[i]*Q[j]
S=[Fr(F[i])-Q2[i] for i in range(2*m+1)]
assert all(S[i]==0 for i in range(m,2*m+1))
degS=max(i for i in range(m) if S[i]!=0)
D=1
for v in Q: D=D*v.denominator//math.gcd(D,v.denominator)
# Laurent expansion of S/(2Q) in powers of 1/X: divide polynomials as series at infinity
def series_div(num, den, nterms):
    # num, den low->high; returns list of (exponent, coeff) for num/den = sum c_e X^e, e from deg(num)-deg(den) downward
    dn=max(i for i in range(len(num)) if num[i]!=0); dd=len(den)-1
    rem=dict((i,Fr(num[i])) for i in range(len(num)) if num[i]!=0)
    out=[]; e=dn-dd
    for _ in range(nterms):
        top=e+dd
        cval=rem.get(top,Fr(0))/den[dd]
        out.append((e,cval))
        if cval:
            for i in range(dd+1):
                rem[e+i]=rem.get(e+i,Fr(0))-cval*den[i]
        e-=1
    return out
twoQ=[2*q for q in Q]
ser=series_div(S,twoQ,8)
nz=[(e,c) for e,c in ser if c!=0]
res={'k':k,'D':D,'degS':degS}
def taylor_pos(G, x0):
    # coefficients of G(x0+y): all > 0 ?
    n=len(G)-1; c=[Fr(g) for g in G]
    for i in range(n):          # repeated synthetic division
        for j in range(n-1,i-1,-1): c[j]+=x0*c[j+1]
    return all(v>0 for v in c)
def lsq(t):
    o={}
    for e1,v1 in t.items():
        for e2,v2 in t.items(): o[e1+e2]=o.get(e1+e2,0)+v1*v2
    return o
def topoly(t):
    lo=min(t); hi=max(t); out=[Fr(0)]*(hi-lo+1)
    for e,v in t.items(): out[e-lo]+=v
    while out and out[-1]==0: out.pop()
    return out
Qd={i:Q[i] for i in range(m+1) if Q[i]!=0}; Fd={i:Fr(F[i]) for i in range(k+1) if F[i]}
if m%2:
    assert [e for e,c in nz[:3]]==[-1,-3,-5]
    r,s,t=[c for e,c in nz[:3]]
    Rhi=dict(Qd); Rhi[-1]=r; Rhi[-3]=s; Rlo=dict(Rhi); Rlo[-5]=2*t
    Dr=D*r; a,b=Dr.numerator,Dr.denominator
    Mq=b*D*(-s); epsq=2*b*D*(-t)/Fr(X1)**2
else:
    assert [e for e,c in nz[:2]]==[-2,-4] and D==1
    c1,c2=[c for e,c in nz[:2]]
    Rhi=dict(Qd); Rhi[-2]=c1; Rlo=dict(Rhi); Rlo[-4]=2*c2
    a,b=0,1; Mq=-c1; epsq=2*(-c2)/Fr(X1)**2
up=lsq(Rhi); 
for e,v in Fd.items(): up[e]=up.get(e,0)-v
up={e:v for e,v in up.items() if v!=0}
lo=dict(Fd)
for e,v in lsq(Rlo).items(): lo[e]=lo.get(e,0)-v
lo={e:v for e,v in lo.items() if v!=0}
ok1=taylor_pos(topoly(up),X1); ok2=taylor_pos(topoly(lo),X1); ok3=taylor_pos(topoly(Rlo),X1)
res.update(sign_hi=ok1,sign_lo=ok2,Rlo_pos=ok3,Mnum=Mq.numerator,Mden=Mq.denominator,b=b,amodb=a%b,
           eps_scaled=math.ceil(epsq*Mq.denominator))
print(json.dumps(res))
