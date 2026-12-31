#!/usr/bin/env python3
"""Driver: prove P_k(x)+1 is never a square for x>=1 (k even, m=k/2).
   Part A: modular sieve, 1 <= x <= x1.
   Part B: l-loop, all real X >= X1 = 2*x1+k-1  (Runge bound, proven in certdata.build).
   usage: run388.py k x1 [ncores]"""
import sys, json, subprocess, time, os
from math import isqrt
from certdata import build, F_poly
k=int(sys.argv[1]); x1=int(sys.argv[2]); nc=int(sys.argv[3]) if len(sys.argv)>3 else 4
X1=2*x1+k-1
t0=time.time()
o=build(k,X1)
Mn,Md,b,am,eps,lmax=o['Mnum'],o['Mden'],o['b'],o['amodb'],o['eps_scaled'],o['lmax']
log=open(f'log2_k{k}.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); log.write(s+'\n'); log.flush()
P(f"k={k} m={o['m']} D={o['D']} b={b} a mod b={am} Mden={Md} Mnum={Mn}")
P(f"x1={x1} X1={X1} lmax={lmax} eps_scaled={eps} rootbounds={o['rootbounds']}")
p=F_poly(k)
def Fval(X): return sum(c*X**i for i,c in enumerate(p))
def exact_check_X(X):
    if X%2==0 or X<k+1: return False
    v=Fval(X); return isqrt(v)**2==v
# small l in python (X would exceed 4e18)
M_over=Mn//Md
lpy=1
while M_over//lpy > (4*10**18)**2: lpy+=1
cands=[]
for l in range(1,lpy):
    if l%b!=am: continue
    # X = ceil(sqrt(M/l)), M=Mn/Md
    num=Mn; den=Md*l
    X=isqrt(num//den)
    while X*X*den<num: X+=1
    d=l*X*X*Md-Mn
    if 0<=d<=eps: cands.append((l,X))
P(f"python small-l part: l in [1,{lpy-1}] done, candidates {cands}")
procs=[]
# sieve chunks
step=(x1+nc-1)//nc
for i in range(nc):
    lo=1+i*step; hi=min(x1,(i+1)*step)
    if lo>hi: continue
    procs.append(('sieve',lo,hi,subprocess.Popen(['./sieve2',str(k),str(lo),str(hi),'12'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True)))
for i in range(nc):
    lo=lpy+(lmax-lpy+1)*i//nc; hi=lpy+(lmax-lpy+1)*(i+1)//nc-1
    procs.append(('lloop',lo,hi,subprocess.Popen(['./lloop4',str(Mn),str(Md),str(b),str(am),str(eps),str(lo),str(hi)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)))
bad=False
for kind,lo,hi,pr in procs:
    out,err=pr.communicate()
    if pr.returncode!=0: P("ERROR",kind,lo,hi,err); bad=True
    for line in out.splitlines():
        if line.startswith('SURV'):
            x=int(line.split()[1]); X=2*x+k-1; sq=exact_check_X(X)
            P(f"  sieve survivor x={x}: exact square? {sq}")
            if sq: bad=True
        elif line.startswith('CAND'):
            f=dict(t.split('=') for t in line.split()[1:]); X=int(f['X'])
            sq=exact_check_X(X); P(f"  l-loop candidate {line}: exact square? {sq}")
            if sq: bad=True
        elif line.startswith('DONE'): P(kind, line)
for l,X in cands:
    if exact_check_X(X): bad=True
P(f"RESULT k={k}: {'SOLUTION OR ERROR FOUND' if bad else 'no x>=1 with P_k(x)+1 a square'}  wall {time.time()-t0:.1f}s")
