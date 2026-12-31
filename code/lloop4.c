/* l-loop with a rigorous double-precision prefilter.
   Candidate condition (exact): D = l*X^2*Mden - Mnum in [0, eps] with X = ceil(sqrt(M/l)).
   Since eps/(2*l*X*Mden) < 1e-6 is checked at start, a candidate needs sqrt(M/l) within 1e-6 below an integer.
   xd = sqrt(fl(M)/l) has |xd - sqrt(M/l)| <= 2^-51 * xd (three roundings, l < 2^53).
   If dist(xd, Z) > xd*2^-50 + 1e-6 the l is rejected; otherwise the exact test is done. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef __int128 s128;
static u128 parse(const char*s){ u128 v=0; for(;*s;s++) v=v*10+(*s-'0'); return v; }
static long double parseld(const char*s){ long double v=0; for(;*s;s++) v=v*10+(*s-'0'); return v; }
static void pr128(u128 v){ char b[50]; int i=49; b[i]=0; do{ b[--i]='0'+(int)(v%10); v/=10;}while(v); fputs(b+i,stdout); }
int main(int argc,char**argv){
  u128 Mn=parse(argv[1]); long double Mld=parseld(argv[1]); u64 Mden=strtoull(argv[2],0,10);
  u64 b=strtoull(argv[3],0,10), am=strtoull(argv[4],0,10); u128 eps=parse(argv[5]);
  u64 llo=strtoull(argv[6],0,10), lhi=strtoull(argv[7],0,10);
  if(lhi >= (1ULL<<53)){ fprintf(stderr,"l too large\n"); return 2; }
  long double Mq=Mld/(long double)Mden; double Md=(double)Mq;
  u64 l=llo+((am+b-(llo%b))%b);
  u64 cnt=0, exact=0, cand=0;
  const double c50=ldexp(1.0,-50);
  enum{B=4096}; static double fl[B]; static int flg[B];
  while(l<=lhi){
    u64 n=(lhi-l)/b+1; if(n>B) n=B;
    double l0=(double)l, bd=(double)b;
    /* eta = eps/(2*l*X*Mden) <= eps/(2*sqrt(M*l)*Mden) is largest at the block's first l; 1.01 covers rounding */
    double etab=(double)((long double)eps/(2.0L*sqrtl(Mq*(long double)l)*(long double)Mden))*1.01+1e-300;
    for(int i=0;i<(int)n;i++){ double li=l0+bd*(double)i; double xd=sqrt(Md/li); double f=xd-floor(xd);
      double dist=fmin(f,1.0-f); flg[i]= (dist <= xd*c50 + etab) ? 1 : 0; }
    for(u64 i=0;i<n;i++){ if(!flg[i]) continue;
      u64 li=l+b*i; exact++;
      u64 X=(u64)ceill(sqrtl(Mq/(long double)li)); u128 Lm=(u128)li*Mden;
      for(;;){ s128 d=(s128)((u128)X*X*Lm-Mn); if(d<0){X++;continue;}
        if((s128)(d-(s128)(Lm*(2*(u128)X-1)))>=0){X--;continue;}
        if((u128)d<=eps){ cand++; printf("CAND l=%llu X=%llu d=",li,X); pr128((u128)d); printf("\n"); }
        break; }
    }
    cnt+=n; l+=b*n;
  }
  printf("DONE llo=%llu lhi=%llu b=%llu am=%llu count=%llu exactpath=%llu candidates=%llu\n",llo,lhi,b,am,cnt,exact,cand);
  return 0;
}
