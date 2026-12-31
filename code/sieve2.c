/* Fast modular sieve for P_k(x)+1 = square (same contract as sieve388).
   Pattern for prime p laid out over words: bit i of word w <-> x = 64w+i (mod 64p) -> residue (64w+i) mod p.
   Segment starting at x0 (multiple of 64) uses words (x0/64 + j) mod p, contiguous => vectorizable AND. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned long long u64;
#define MAXP 400
static int P[MAXP], np=0; static unsigned char *ok[MAXP]; static u64 *pat[MAXP]; static double frac[MAXP];
static int isprime(int n){ if(n<2) return 0; for(int d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
int main(int argc,char**argv){
  int k=atoi(argv[1]); u64 xlo=strtoull(argv[2],0,10), xhi=strtoull(argv[3],0,10);
  int NAND = argc>4? atoi(argv[4]) : 16;
  for(int p=k+1; p<4000 && np<MAXP; p++) if(isprime(p)){
    unsigned char *sq=calloc(p,1); for(long t=0;t<p;t++) sq[(t*t)%p]=1;
    unsigned char *o=malloc(p); int cnt=0;
    for(int r=0;r<p;r++){ long v=1; for(int i=0;i<k;i++) v=v*((r+i)%p)%p; v=(v+1)%p; o[r]=sq[v]; cnt+=o[r]; }
    free(sq); ok[np]=o; frac[np]=(double)cnt/p; P[np++]=p;
  }
  for(int a=0;a<np;a++) for(int c=a+1;c<np;c++){
    int ka=P[a]<1200, kc=P[c]<1200; int swap=(kc&&!ka)||(ka==kc&&frac[c]<frac[a]);
    if(swap){int t=P[a];P[a]=P[c];P[c]=t; unsigned char*u=ok[a];ok[a]=ok[c];ok[c]=u; double f=frac[a];frac[a]=frac[c];frac[c]=f;}
  }
  for(int j=0;j<NAND;j++){ int p=P[j]; pat[j]=aligned_alloc(64, ((2*p*8+63)/64)*64);
    for(int w=0;w<2*p;w++){ u64 x=0; for(int i=0;i<64;i++) if(ok[j][((u64)(w%p)*64+i)%p]) x|=1ULL<<i; pat[j][w]=x; } }
  const u64 SW=1<<13; u64 *seg=aligned_alloc(64,SW*8);
  u64 x0=xlo-(xlo%64), surv=0, tested=0;
  for(; x0<=xhi; x0+=SW*64){
    { int p=P[0]; u64 idx=(x0/64)%p; const u64*pt=pat[0]; u64 j=0;
      while(j<SW){ u64 run=SW-j; if(run>(u64)p) run=p; for(u64 t=0;t<run;t++) seg[j+t]=pt[idx+t]; j+=run; idx+=run; if(idx>=(u64)p) idx-=p; } }
    for(int q=1;q<NAND;q++){ int p=P[q]; u64 idx=(x0/64)%p; const u64*pt=pat[q]; u64 j=0;
      while(j<SW){ u64 run=SW-j; if(run>(u64)p) run=p; for(u64 t=0;t<run;t++) seg[j+t]&=pt[idx+t]; j+=run; idx+=run; if(idx>=(u64)p) idx-=p; } }
    for(u64 w=0;w<SW;w++){ u64 bb=seg[w]; while(bb){ int i=__builtin_ctzll(bb); bb&=bb-1;
        u64 x=x0+64*w+i; if(x<xlo||x>xhi) continue; tested++;
        int alive=1; for(int j=NAND;j<np;j++){ if(!ok[j][x%P[j]]){alive=0;break;} }
        if(alive){ surv++; printf("SURV %llu\n",x); } } }
  }
  printf("DONE k=%d xlo=%llu xhi=%llu primes=%d and=%d tested_after_and=%llu survivors=%llu\n",k,xlo,xhi,np,NAND,tested,surv);
  return 0;
}
