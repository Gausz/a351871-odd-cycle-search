/* anchor128.c — odd-cycle anchor search for OEIS A351871 (Gerbicz's conjecture).
   Author: Juan Oliver (code written with AI assistance).

   Fact used: every odd cycle with minimum term m contains three consecutive terms
   (g*r, g*s, m) with g>=3 odd, r,s odd, gcd(r,s)=1, r+s=m-g, g*r>=m, g*s>=m.
   For each such seed the forward orbit is followed until a term drops below m
   (seed cannot lie on a cycle with minimum m), a term reaches 2^CAP (escaped:
   NOT excluded above the cap), or it returns to the seed (CYCLE CANDIDATE).

   Rigorous output when no candidate and no step_limit are reported:
     there is no odd cycle with minimum in [m0,m1] and maximum < 2^capbits.

   Values are unsigned 128-bit integers, so capbits may be up to 125.

   usage:   ./anchor128 m0 m1 steps capbits
   example: ./anchor128 4003 5001 100000 120 > anchor128_4003_5001.txt

   Output: a PROGRESS line every 25 anchors (so partial progress is visible),
   RECORD lines whenever an orbit returns below m from a new maximum height,
   CYCLE CANDIDATE / STEP_LIMIT lines if they ever occur, and a final summary. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static inline int ctz128(u128 v){
  u64 lo=(u64)v; if(lo) return __builtin_ctzll(lo);
  return 64+__builtin_ctzll((u64)(v>>64));
}
static inline int bitlen128(u128 v){
  u64 hi=(u64)(v>>64); if(hi) return 128-__builtin_clzll(hi);
  u64 lo=(u64)v; return lo?64-__builtin_clzll(lo):0;
}
static inline u64 gcd64(u64 a,u64 b){
  if(!a) return b; if(!b) return a;
  int s=__builtin_ctzll(a|b); a>>=__builtin_ctzll(a);
  do{ b>>=__builtin_ctzll(b); if(a>b){u64 t=a;a=b;b=t;} b-=a; }while(b);
  return a<<s;
}
static inline u128 gcd128(u128 a,u128 b){
  if(!(a>>64) && !(b>>64)) return gcd64((u64)a,(u64)b);
  if(!a) return b; if(!b) return a;
  int s=ctz128(a|b); a>>=ctz128(a);
  do{
    b>>=ctz128(b);
    if(a>b){u128 t=a;a=b;b=t;}
    b-=a;
    if(!(a>>64) && !(b>>64)) return ((u128)gcd64((u64)a,(u64)b))<<s;
  }while(b);
  return a<<s;
}
static void put128(FILE*f,u128 v){
  char buf[48]; int i=47; buf[i]=0;
  if(!v){ fputc('0',f); return; }
  while(v){ buf[--i]='0'+(int)(v%10); v/=10; }
  fputs(buf+i,f);
}

int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage: %s m0 m1 steps capbits(<=125)\n",argv[0]); return 1; }
  u64 m0=strtoull(argv[1],0,10), m1=strtoull(argv[2],0,10);
  long long steps=atoll(argv[3]); int cap=atoi(argv[4]);
  if(cap<8||cap>125||m0<1||m1<m0||steps<1){ fprintf(stderr,"invalid arguments\n"); return 1; }
  u128 CAP=((u128)1)<<cap;
  if(m0%2==0) m0++;
  unsigned long long nb=0,ne=0,ns=0,nc=0,seeds=0,tot_steps=0;
  unsigned long long hist[128]={0}; int record=0;
  time_t t0=time(0); long anchors=0;
  printf("START m=[%llu,%llu] steps=%lld capbits=%d\n",(unsigned long long)m0,(unsigned long long)m1,steps,cap);
  fflush(stdout);
  for(u64 m=m0;m<=m1;m+=2){
    for(u64 g=3; g+2<=m; g+=2){
      u64 low=(m+g-1)/g; if(!(low&1)) low++;
      u64 tot=m-g; if(tot<2*low) continue;
      for(u64 r=low; r<=tot-low; r+=2){
        u64 s=tot-r; if(gcd64(r,s)!=1) continue;
        u128 x0=(u128)g*r, y0=(u128)g*s, x=x0, y=y0, hi=(x0>y0?x0:y0);
        long long i; int st=2; seeds++;
        for(i=0;i<steps;i++){
          u128 d=gcd128(x,y); u128 z=d+x/d+y/d;
          x=y; y=z;
          if(y<m){st=0;break;}
          if(y>=CAP){st=1;break;}
          if(y>hi) hi=y;
          if(x==x0&&y==y0){ st=3; break; }
        }
        tot_steps+=(unsigned long long)i;
        if(st==0){
          int b=bitlen128(hi); nb++; hist[b]++;
          if(b>record){ record=b;
            printf("RECORD m=%llu seed=(",(unsigned long long)m); put128(stdout,x0); printf(",");
            put128(stdout,y0); printf(") peak_bits=%d peak=",b); put128(stdout,hi); printf("\n"); fflush(stdout); }
        } else if(st==1) ne++;
        else if(st==2){ ns++;
          printf("STEP_LIMIT m=%llu seed=(",(unsigned long long)m); put128(stdout,x0); printf(",");
          put128(stdout,y0); printf(")\n"); fflush(stdout); }
        else { nc++;
          printf("CYCLE CANDIDATE m=%llu seed=(",(unsigned long long)m); put128(stdout,x0); printf(",");
          put128(stdout,y0); printf(") period=%lld\n",i+1); fflush(stdout); }
      }
    }
    if(++anchors%25==0){
      printf("PROGRESS m=%llu seeds=%llu returned=%llu escaped=%llu step_limit=%llu candidates=%llu elapsed=%lds\n",
        (unsigned long long)m,seeds,nb,ne,ns,nc,(long)(time(0)-t0));
      fflush(stdout);
    }
  }
  printf("m=[%llu,%llu] capbits=%d seeds=%llu returned_below=%llu escaped_cap=%llu step_limit=%llu cycle_candidates=%llu avg_steps=%.1f elapsed=%lds\n",
    (unsigned long long)m0,(unsigned long long)m1,cap,seeds,nb,ne,ns,nc,
    seeds?(double)tot_steps/seeds:0.0,(long)(time(0)-t0));
  printf("peak bit-length of orbits that returned below m:");
  for(int b=0;b<128;b++) if(hist[b]) printf(" %d:%llu",b,hist[b]);
  printf("\n");
  if(nc==0&&ns==0) printf("RESULT: no odd cycle with minimum in [%llu,%llu] and maximum < 2^%d\n",
    (unsigned long long)m0,(unsigned long long)m1,cap);
  else printf("RESULT: NOT clean - inspect CYCLE CANDIDATE / STEP_LIMIT lines above\n");
  return 0;
}
