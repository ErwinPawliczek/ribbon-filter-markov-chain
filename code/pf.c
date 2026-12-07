// First-failure probability via exact coin model. usage: pf w m n trials seed force0 smash
// smash: RocksDB-style; starts drawn on m-w+1+2*(smash) then clamped (smash = l)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t S[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t rnd(void){uint64_t r=rotl(S[1]*5,7)*9,t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rotl(S[3],45);return r;}
static void seed(uint64_t s){for(int i=0;i<4;i++){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;S[i]=z^(z>>31);}}
static inline uint64_t below(uint64_t n){return (uint64_t)(((u128)rnd()*n)>>64);}
int main(int c,char**v){int w=atoi(v[1]);long m=atol(v[2]),n=atol(v[3]),T=atol(v[4]);seed(atoll(v[5]));int f0=atoi(v[6]);long sm=c>7?atol(v[7]):0;
 long nb=m-w+1;uint32_t*cnt=malloc(4*nb);u128 wm=(w==128)?~(u128)0:(((u128)1<<w)-1);long fail=0;
 for(long t=0;t<T;t++){memset(cnt,0,4*nb);
  if(getenv("POIS")){double lam=(double)n/nb;for(long s=0;s<nb;s++){double L=__builtin_exp(-lam),p=1;int k=0;do{k++;p*=(rnd()>>11)*0x1.0p-53;}while(p>L);cnt[s]=k-1;}}else for(long i=0;i<n;i++){long s=(long)below(nb+2*sm)-sm; if(s<0)s=0; if(s>=nb)s=nb-1; cnt[s]++;}
  u128 occ=0;int bad=0;
  for(long s=0;s<nb&&!bad;s++){for(uint32_t k=0;k<cnt[s];k++){u128 r=((u128)rnd()<<64)|rnd();r&=wm;if(f0)r|=1;u128 a=~occ&r;if(!a){bad=1;break;}occ|=a&(~a+1);}occ>>=1;}
  fail+=bad;}
 printf("%d %ld %ld %d %ld %ld %.6f\n",w,m,n,f0,sm,T,(double)fail/T);return 0;}
