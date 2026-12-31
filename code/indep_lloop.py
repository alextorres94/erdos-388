#!/usr/bin/env python3
"""Independent exact l-loop (pure Python integers). Reads ind_<k>.json (from indep_data.py).
For l = amodb (mod b) in [llo, lhi]: X = ceil(sqrt(M/l)) exactly; candidate iff l*X^2*Mden - Mnum <= eps.
Each candidate: exact test of F(X) being a square.   usage: indep_lloop.py k llo lhi"""
import sys, json
from math import isqrt
k=int(sys.argv[1]); llo=int(sys.argv[2]); lhi=int(sys.argv[3])
o=json.load(open(f'ind_{k}.json'))
Mn,Md,b,am,eps=o['Mnum'],o['Mden'],o['b'],o['amodb'],o['eps_scaled']
m=k//2
def Fv(X):
    v=1
    for i in range(1,m+1): v*=X*X-(2*i-1)**2
    return v+4**m
l=llo+((am-llo)%b); n=0; cand=0
while l<=lhi:
    q=Mn//(Md*l)                      # floor(M/l)
    X=isqrt(q)
    while X*X*l*Md < Mn: X+=1         # now X = ceil(sqrt(M/l))
    d=l*X*X*Md-Mn
    if d<=eps:
        cand+=1
        v=Fv(X); sq=isqrt(v)**2==v
        print("cand",l,X,d,"square" if sq else "not square")
        if sq: print("SOLUTION?!")
    n+=1; l+=b
print(f"INDEP-L k={k} l in [{llo},{lhi}] step {b} residue {am}: {n} values, {cand} candidates")
