/* l-loop: for each l in [llo,lhi] with l = amodb (mod b), let X = ceil(sqrt(M/l)), M = Mnum/Mden.
   Report X if 0 <= l*X^2*Mden - Mnum <= eps_scaled  (exact, arithmetic mod 2^128, see notes).
   Usage: lloop388 Mnum Mden b amodb eps_scaled llo lhi */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef __int128 s128;
static u128 parse(const char*s){ u128 v=0; for(;*s;s++) v=v*10+(*s-'0'); return v; } /* mod 2^128 */
static long double parseld(const char*s){ long double v=0; for(;*s;s++) v=v*10+(*s-'0'); return v; }
static void pr128(u128 v){ char b[50]; int i=49; b[i]=0; do{ b[--i]='0'+(int)(v%10); v/=10;}while(v); fputs(b+i,stdout); }
int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage\n");return 1;}
  u128 Mn=parse(argv[1]); long double Mld=parseld(argv[1]); u64 Mden=strtoull(argv[2],0,10);
  u64 b=strtoull(argv[3],0,10), am=strtoull(argv[4],0,10); u128 eps=parse(argv[5]);
  u64 llo=strtoull(argv[6],0,10), lhi=strtoull(argv[7],0,10);
  long double Mq=Mld/(long double)Mden; double Md=(double)Mq;
  u64 l=llo + ((am + b - (llo%b))%b);
  u64 cnt=0, adj=0, cand=0;
  for(; l<=lhi; l+=b){
    cnt++;
    double xd = sqrt(Md/(double)l);
    if(xd > 4.0e18){ fprintf(stderr,"X too large at l=%llu\n",l); return 2; }
    u64 X=(u64)ceil(xd);
    u128 Lm=(u128)l*Mden;
    for(;;){
      s128 d=(s128)((u128)X*X*Lm - Mn);            /* l*X^2*Mden - Mnum, exact when |.|<2^127 */
      if(d<0){ X++; adj++; continue; }
      s128 dp = d - (s128)(Lm*(2*(u128)X-1));        /* l*(X-1)^2*Mden - Mnum */
      if(dp>=0){ X--; adj++; continue; }
      if((u128)d <= eps){ cand++; printf("CAND l=%llu X=%llu d=",l,X); pr128((u128)d); printf("\n"); }
      break;
    }
  }
  printf("DONE llo=%llu lhi=%llu b=%llu am=%llu count=%llu adjust=%llu candidates=%llu\n",llo,lhi,b,am,cnt,adj,cand);
  return 0;
}
