/* Independent sieve: primes chosen in [4001, 9000] (disjoint from sieve388's < 4000),
   plain loop over x with incrementally maintained residues; Euler criterion tables.
   usage: indep_sieve k xlo xhi */
#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
#define NP 48
int main(int c,char**v){ int k=atoi(v[1]); u64 lo=strtoull(v[2],0,10), hi=strtoull(v[3],0,10);
  int P[NP]; unsigned char *ok[NP]; int n=0;
  for(int p=4001;n<NP;p++){ int pr=1; for(int d=2;d*d<=p;d++) if(p%d==0){pr=0;break;} if(!pr) continue;
    ok[n]=malloc(p);
    for(int r=0;r<p;r++){ long long t=1; for(int i=0;i<k;i++) t=t*((r+i)%p)%p; t=(t+1)%p;
      /* Euler: t^((p-1)/2) */ long long e=(p-1)/2, base=t, res=1; while(e){ if(e&1) res=res*base%p; base=base*base%p; e>>=1; }
      ok[n][r]= (t==0 || res==1); }
    P[n++]=p; }
  int res[NP]; for(int j=0;j<n;j++) res[j]=lo%P[j];
  u64 surv=0;
  for(u64 x=lo;x<=hi;x++){
    int j=0; while(j<n && ok[j][res[j]]) j++;
    if(j==n){ surv++; printf("SURV %llu\n",x); }
    for(j=0;j<n;j++){ if(++res[j]==P[j]) res[j]=0; }
  }
  printf("INDEP-SIEVE k=%d x in [%llu,%llu]: survivors %llu (primes %d..%d)\n",k,lo,hi,surv,P[0],P[n-1]);
}
