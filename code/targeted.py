import re,subprocess,random
random.seed(388)
out=[]
for k in [38,42,44,48]:
    main=open(f'log2_k{k}.txt').read()
    mc=sorted(set((int(a),int(b)) for a,b in re.findall(r'CAND l=(\d+) X=(\d+)',main)))
    pick=random.sample(mc,min(5,len(mc)))
    for l0,X0 in sorted(pick):
        lo=max(1,l0-100000); hi=l0+100000
        r=subprocess.run(['python3','code/indep_lloop.py',str(k),str(lo),str(hi)],capture_output=True,text=True).stdout
        ind=set((int(a),int(b)) for a,b in re.findall(r'^cand (\d+) (\d+)',r,re.M))
        sq=[ln for ln in r.splitlines() if ln.startswith('cand') and ln.endswith(' square') and not ln.endswith('not square')]
        mcs=set(c for c in mc if lo<=c[0]<=hi)
        line=f"k={k} window [{lo},{hi}] around main candidate l={l0}: independent {sorted(ind)}; main {sorted(mcs)}; identical {ind==mcs}; squares {len(sq)}"
        print(line); out.append(line)
open('indep_targeted.txt','w').write('\n'.join(out)+'\n')
