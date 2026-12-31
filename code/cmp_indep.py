import re,glob
out=[]
for f in sorted(glob.glob('indep_l_*.txt')):
    k=int(re.match(r'indep_l_(\d+)',f.split('/')[-1]).group(1))
    t=open(f).read()
    lo,hi=map(int,re.search(r'l in \[(\d+),(\d+)\]',t).groups())
    ind=set((int(a),int(b)) for a,b in re.findall(r'^cand (\d+) (\d+)',t,re.M))
    main=open(f'log2_k{k}.txt').read()
    mc=set((int(a),int(b)) for a,b in re.findall(r'CAND l=(\d+) X=(\d+)',main))
    # python small-l part candidates
    for a,b in re.findall(r'\((\d+), (\d+)\)', re.search(r'python small-l part.*',main).group(0)): mc.add((int(a),int(b)))
    mcs=set(c for c in mc if lo<=c[0]<=hi)
    nsq=any(ln.startswith('cand') and not ln.endswith('not square') for ln in t.splitlines())
    line=f"{f}: l in [{lo},{hi}]  independent candidates {len(ind)}, main-run candidates in range {len(mcs)}, identical: {ind==mcs}, any square: {nsq}"
    out.append(line); print(line)
open('indep_compare.txt','w').write('\n'.join(out)+'\n')
