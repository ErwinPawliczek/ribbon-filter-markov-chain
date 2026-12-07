// Homogeneous ribbon: build with n keys (dependent rows dropped), then measure p_span = P(random query row in rowspace)
// w=128, forced c0, smash optional (w/4). usage: homog m n trials queries seed smash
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
static inline int ctz128(u128 x){uint64_t lo=(uint64_t)x;return lo?__builtin_ctzll(lo):64+__builtin_ctzll((uint64_t)(x>>64));}
const int w=128;
static long getstart(long nb,int sm){ if(!sm) return below(nb); long s=(long)below(nb+w/2); s=s<w/4?0:s-w/4; return s>nb-1?nb-1:s;}
// returns 1 if inserted, 0 if dependent
static int add(u128*slot,long s,u128 c){for(;;){if(!c)return 0;int tz=ctz128(c);s+=tz;c>>=tz;if(!slot[s]){slot[s]=c;return 1;}c^=slot[s];}}
int main(int a,char**v){long m=atol(v[1]),n=atol(v[2]),T=atol(v[3]),Qn=atol(v[4]);seed(atoll(v[5]));int sm=atoi(v[6]);
 long nb=m-w+1;u128*slot=malloc(sizeof(u128)*m);double tot=0;long dep=0;
 for(long t=0;t<T;t++){memset(slot,0,sizeof(u128)*m);
  for(long i=0;i<n;i++){u128 c=((u128)rnd()<<64)|rnd();c|=1;dep+=!add(slot,getstart(nb,sm),c);}
  long in=0;for(long q=0;q<Qn;q++){u128 c=((u128)rnd()<<64)|rnd();c|=1;long s=getstart(nb,sm);
    // reduce without storing
    for(;;){if(!c){in++;break;}int tz=ctz128(c);s+=tz;c>>=tz;if(!slot[s])break;c^=slot[s];}}
  tot+=(double)in/Qn;}
 printf("%ld %ld %d p_span=%.6g dep_per_build=%.4f\n",m,n,sm,tot/T,(double)dep/T);return 0;}
