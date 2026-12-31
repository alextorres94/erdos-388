/* Modular sieve for P_k(x)+1 = square, x in [xlo, xhi].
   For primes p > k, x survives p iff P_k(x)+1 mod p is 0 or a quadratic residue.
   Usage: sieve388 k xlo xhi   (prints survivors, then a summary line) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned long long u64;
#define MAXP 400
static int P[MAXP], np=0;
static unsigned char *ok[MAXP];      /* ok[j][r] for residue r mod P[j] */
static u64 *pat[MAXP];               /* pat[j][rho]: 64 bits for x = rho..rho+63 mod p */
static double frac[MAXP];
static int isprime(int n){ if(n<2) return 0; for(int d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage\n");return 1;}
  int k=atoi(argv[1]); u64 xlo=strtoull(argv[2],0,10), xhi=strtoull(argv[3],0,10);
  int NAND = argc>4? atoi(argv[4]) : 12;
  for(int p=k+1; p<4000 && np<MAXP; p++) if(isprime(p)){
    unsigned char *sq=calloc(p,1); for(long t=0;t<p;t++) sq[(t*t)%p]=1;
    unsigned char *o=malloc(p); int cnt=0;
    for(int r=0;r<p;r++){ long v=1; for(int i=0;i<k;i++) v=v*((r+i)%p)%p; v=(v+1)%p; o[r]=sq[v]; cnt+=o[r]; }
    free(sq); ok[np]=o; frac[np]=(double)cnt/p; P[np++]=p;
  }
  /* order: put the NAND strongest primes (smallest surviving fraction) among p<1200 first */
  for(int a=0;a<np;a++) for(int c=a+1;c<np;c++){
    int ka = P[a]<1200, kc=P[c]<1200;
    int swap = (kc && !ka) || (ka==kc && frac[c]<frac[a]);
    if(swap){int t=P[a];P[a]=P[c];P[c]=t; unsigned char*u=ok[a];ok[a]=ok[c];ok[c]=u; double f=frac[a];frac[a]=frac[c];frac[c]=f;}
  }
  double prod=1; for(int j=0;j<np;j++) prod*=frac[j];
  fprintf(stderr,"k=%d primes=%d (%d..), AND-stage %d primes, product of fractions %.3e\n",k,np,P[0],NAND,prod);
  for(int j=0;j<NAND;j++){
    int p=P[j]; pat[j]=malloc(sizeof(u64)*p);
    for(int rho=0;rho<p;rho++){ u64 w=0; for(int i=0;i<64;i++) if(ok[j][(rho+i)%p]) w|=1ULL<<i; pat[j][rho]=w; }
  }
  const u64 SW=1<<14;  /* words per segment */
  u64 *seg=malloc(SW*8);
  u64 x0=xlo - (xlo%64), surv=0, tested=0;
  for(; x0<=xhi; x0+=SW*64){
    for(u64 w=0;w<SW;w++) seg[w]=~0ULL;
    for(int j=0;j<NAND;j++){
      int p=P[j]; u64 rho=x0%p, st=64%p; const u64*pt=pat[j];
      for(u64 w=0;w<SW;w++){ seg[w]&=pt[rho]; rho+=st; if(rho>=(u64)p) rho-=p; }
    }
    for(u64 w=0;w<SW;w++){ u64 b=seg[w]; while(b){ int i=__builtin_ctzll(b); b&=b-1;
        u64 x=x0+64*w+i; if(x<xlo||x>xhi) continue; tested++;
        int alive=1; for(int j=NAND;j<np;j++){ if(!ok[j][x%P[j]]){alive=0;break;} }
        if(alive){ surv++; printf("SURV %llu\n",x); }
    } }
  }
  printf("DONE k=%d xlo=%llu xhi=%llu primes=%d and=%d tested_after_and=%llu survivors=%llu\n",k,xlo,xhi,np,NAND,tested,surv);
  return 0;
}
