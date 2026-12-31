#!/bin/sh
# independent checks; results in indep_*.txt
set -e
X1_30=2000000029; X1_34=200000000033; X1_38=1200000000037; X1_42=66000000000041; X1_44=1000000000043; X1_48=36000000000047
for k in 30 34 38 42 44 48; do eval X1=\$X1_$k; python3 code/indep_data.py $k $X1 > ind_$k.json; done
# full independent l-loop for k=30 and k=34
python3 code/indep_lloop.py 30 1 148910850 > indep_l_30.txt
python3 code/indep_lloop.py 34 1 150668311 > indep_l_34.txt
# slices (first, middle, last) for k=38,42,44,48
for k in 38 42 44 48; do
  lmax=$(grep -o "lmax=[0-9]*" log2_k$k.txt | head -1 | cut -d= -f2)
  lpy=$(python3 -c "
import json;o=json.load(open('ind_$k.json'));M=o['Mnum']//o['Mden'];l=1
while M//l>(4*10**18)**2: l+=1
print(l)")
  b=$(python3 -c "import json;print(json.load(open('ind_$k.json'))['b'])")
  w=$((2000000*b))
  mid=$((lmax/2))
  python3 code/indep_lloop.py $k 1 $w > indep_l_${k}_a.txt
  python3 code/indep_lloop.py $k $mid $((mid+w)) > indep_l_${k}_b.txt
  python3 code/indep_lloop.py $k $((lmax-w)) $lmax > indep_l_${k}_c.txt
done
