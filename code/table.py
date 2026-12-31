import re,sys
rows=[]
for k in [30,34,38,42,44,48]:
    t=open(f'log2_k{k}.txt').read()
    x1=re.search(r'x1=(\d+)',t).group(1)
    surv=sum(int(v) for v in re.findall(r'survivors=(\d+)',t))
    cnt=sum(int(v) for v in re.findall(r'count=(\d+)',t))
    py=re.search(r'python small-l part: l in \[1,(\d+)\]',t).group(1)
    b=int(re.search(r' b=(\d+)',t).group(1)); am=int(re.search(r'a mod b=(\d+)',t).group(1))
    npy=sum(1 for l in range(1,int(py)+1) if l%b==am)
    cand=len(re.findall(r'l-loop candidate',t))
    sq=len(re.findall(r'exact square\? True',t))
    wall=re.search(r'wall ([\d.]+)s',t).group(1)
    res='none' if 'no x>=1' in t else 'ERROR'
    rows.append(f"| {k} | {int(x1):.2e} | {surv} | {cnt+npy:,} | {cand} (squares: {sq}) | {float(wall):.0f} s |")
print('\n'.join(rows))
