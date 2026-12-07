// Ribbon construction simulators.
//  mode 0: real on-the-fly banding (w<=64), counts failed rows (failed rows dropped, run continues)
//  mode 1: "coin model": each row scans its window, takes first free slot whose coin is 1.
// usage: sim mode w m eps trials seed force0 [histfile]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned __int128 u128;
static uint64_t S[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t rnd(void){uint64_t r=rotl(S[1]*5,7)*9,t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rotl(S[3],45);return r;}
static void seed(uint64_t s){for(int i=0;i<4;i++){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;S[i]=z^(z>>31);}}
static inline uint64_t below(uint64_t n){return (uint64_t)(((u128)rnd()*n)>>64);}
static inline int ctz128(u128 x){uint64_t lo=(uint64_t)x;return lo?__builtin_ctzll(lo):64+__builtin_ctzll((uint64_t)(x>>64));}
static inline int pop128(u128 x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}

int main(int argc,char**argv){
  int mode=atoi(argv[1]),w=atoi(argv[2]);long m=atol(argv[3]);double eps=atof(argv[4]);
  long trials=atol(argv[5]);seed(atoll(argv[6]));int force0=atoi(argv[7]);
  const char*hf=argc>8?argv[8]:NULL;
  long n=(long)floor(m/(1.0+eps)+0.5);
  long nb=m-w+1;
  uint32_t*cnt=malloc(sizeof(uint32_t)*nb);
  uint64_t*slot=mode==0?malloc(sizeof(uint64_t)*m):NULL;
  double*hist=calloc(w+2,sizeof(double));
  u128 wmask=(w==128)?~(u128)0:(((u128)1<<w)-1);
  long anyfail=0;double totfail=0;
  for(long t=0;t<trials;t++){
    memset(cnt,0,sizeof(uint32_t)*nb);
    for(long i=0;i<n;i++)cnt[below(nb)]++;
    long fails=0;
    if(mode==0){
      memset(slot,0,sizeof(uint64_t)*m);
      for(long s=0;s<nb;s++)for(uint32_t k=0;k<cnt[s];k++){
        uint64_t c=rnd(); if(w<64)c&=(1ULL<<w)-1; if(force0)c|=1;
        long p=s;
        for(;;){ if(!c){fails++;break;} int tz=__builtin_ctzll(c); p+=tz; c>>=tz;
          if(!slot[p]){slot[p]=c;break;} c^=slot[p]; }
      }
    } else {
      u128 occ=0; // bit j = slot s+j occupied
      for(long s=0;s<nb;s++){
        for(uint32_t k=0;k<cnt[s];k++){
          if(hf) hist[pop128(occ)]+=1;
          u128 r=((u128)rnd()<<64)|rnd(); r&=wmask; if(force0)r|=1;
          u128 av=~occ&r;
          if(!av){fails++;continue;}
          occ|=av&(~av+1);
        }
        occ>>=1;
      }
    }
    if(fails)anyfail++; totfail+=fails;
  }
  printf("mode=%d w=%d m=%ld n=%ld eps=%.5f trials=%ld Pfail=%.6g meanfails=%.6g\n",mode,w,m,n,eps,trials,(double)anyfail/trials,totfail/trials);
  if(hf){FILE*f=fopen(hf,"w");double tot=0;for(int i=0;i<=w;i++)tot+=hist[i];for(int i=0;i<=w;i++)fprintf(f,"%d %.10g\n",i,hist[i]/tot);fclose(f);}
  return 0;
}
