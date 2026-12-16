/* Odd-cycle anchor search for A351871 (Gerbicz). Every odd cycle with minimum m
   contains consecutive terms (g*r, g*s, m), g>=3 odd, r,s odd, gcd(r,s)=1, r+s=m-g,
   g*r>=m, g*s>=m. From such a seed the orbit of a true cycle returns to the seed
   without any term < m. Values are capped at 2^CAP_BITS (uint64): an orbit exceeding
   the cap is "escaped" = NOT excluded rigorously above the cap.
   Rigorous output: no odd cycle with min in [m0,m1] and max < 2^CAP_BITS and period <= STEPS.
   usage: ./anchor m0 m1 steps capbits  */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
static inline u64 G(u64 a,u64 b){ if(!a) return b; if(!b) return a;
  int s=__builtin_ctzll(a|b); a>>=__builtin_ctzll(a);
  do{ b>>=__builtin_ctzll(b); if(a>b){u64 t=a;a=b;b=t;} b-=a; }while(b); return a<<s; }
int main(int argc,char**argv){
  u64 m0=atoll(argv[1]), m1=atoll(argv[2]); long steps=atol(argv[3]); int cap=atoi(argv[4]);
  u64 CAP=(cap>=63)?(~0ULL>>1):(1ULL<<cap);
  if(m0%2==0) m0++;
  unsigned long long nb=0,ne=0,ns=0,seeds=0,tot_steps=0; int hist[64]={0};
  for(u64 m=m0;m<=m1;m+=2){
    for(u64 g=3; g+2<=m; g+=2){
      u64 low=(m+g-1)/g; if(!(low&1)) low++;
      u64 tot=m-g; if(tot<2*low) continue;
      for(u64 r=low; r<=tot-low; r+=2){
        u64 s=tot-r; if(G(r,s)!=1) continue;
        u64 x0=g*r,y0=g*s,x=x0,y=y0,hi=y0>x0?y0:x0; long i; int st=2; seeds++;
        for(i=0;i<steps;i++){
          u64 d=G(x,y); u64 z=d+(x/d)+(y/d);   /* (x+y)/d without overflow */
          x=y; y=z;
          if(y<m){st=0;break;}
          if(y>=CAP){st=1;break;}
          if(y>hi) hi=y;
          if(x==x0&&y==y0){ printf("CYCLE CANDIDATE m=%llu seed=(%llu,%llu) period=%ld\n",
              (unsigned long long)m,(unsigned long long)x0,(unsigned long long)y0,i+1); fflush(stdout); st=3; break; }
        }
        tot_steps+=i;
        if(st==0){nb++; hist[63-__builtin_clzll(hi)]++;}
        else if(st==1) ne++;
        else if(st==2){ns++; printf("STEP_LIMIT m=%llu seed=(%llu,%llu)\n",(unsigned long long)m,(unsigned long long)x0,(unsigned long long)y0);}
      }
    }
  }
  printf("m=[%llu,%llu] seeds=%llu returned_below=%llu escaped_cap=%llu step_limit=%llu avg_steps=%.1f\n",
    (unsigned long long)m0,(unsigned long long)m1,seeds,nb,ne,ns,(double)tot_steps/seeds);
  printf("peak bit-length of orbits that returned below m:");
  for(int b=0;b<64;b++) if(hist[b]) printf(" %d:%d",b+1,hist[b]); printf("\n");
  return 0;
}
