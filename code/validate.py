import sys, json, random
from fractions import Fraction as Fr
from math import isqrt
from certdata import F_poly, sqrt_series
import math
def data(k):
    p=F_poly(k); m,c=sqrt_series(p,k+12)
    Q=[c[i] for i in range(m+1)]
    D=1
    for v in Q: D=D*v.denominator//math.gcd(D,v.denominator)
    tail=[(m-i,c[i]) for i in range(m+1,k+12) if c[i]!=0]
    return p,m,Q,D,tail
def Fval(p,X): return sum(a*X**i for i,a in enumerate(p))
def Qval(Q,m,X): return sum(Q[i]*Fr(X)**(m-i) for i in range(m+1))
# (1) k=6 identity at the solution X=9
p,m,Q,D,tail=data(6)
X=9; Y=isqrt(Fval(p,X)); assert Y*Y==Fval(p,X)
r=tail[0][1]; Dr=D*r; a,b=Dr.numerator,Dr.denominator
N=D*(Y-Qval(Q,m,X)); L=b*X*N-a
T=D*X*(Y-Qval(Q,m,X))-Dr
print("k=6 X=9 Y",Y,"D",D,"N",N,"L",L,"b*T",b*T,"l mod b",(-L)%b,"a mod b",a%b, "bX|(a+L)", (a+L)%(b*X)==0)
# (2) numeric check of the T bounds for k in list at random odd X >= X1
PREC=10**400
for k,X1 in [(30,2*10**9),(34,2*10**11),(38,10**12),(42,3*10**13),(44,10**12),(48,2*10**13)]:
    p,m,Q,D,tail=data(k)
    worst=0
    for trial in range(200):
        X = X1 + random.randrange(0, 10**random.randrange(1,15))*2 + (0 if X1%2 else 1)
        if trial==0: X=X1+ (0 if X1%2 else 1)
        Fv=Fval(p,X)
        sq=Fr(isqrt(Fv*PREC*PREC), PREC)         # sqrt(F) to 400 digits, from below
        if m%2:
            r,s,t=tail[0][1],tail[1][1],tail[2][1]
            T=D*X*(sq-Qval(Q,m,X))-D*r
            lo=D*s/Fr(X)**2+2*D*t/Fr(X)**4; hi=D*s/Fr(X)**2
        else:
            cc,c2=tail[0][1],tail[1][1]
            T=(sq-Qval(Q,m,X))
            lo=cc/Fr(X)**2+2*c2/Fr(X)**4; hi=cc/Fr(X)**2
        assert lo<T<hi, (k,X)
        worst=max(worst, float((T-hi)/(lo-hi)))
    print("k",k,"bounds hold on 200 random X >= X1; max position of T inside (hi->lo) interval:",round(worst,4))
