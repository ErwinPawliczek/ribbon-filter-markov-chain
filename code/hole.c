// measure h(Q)=P(frontier column left empty | Q after arrivals at that column); w=128, no fails expected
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
static inline int pop128(u128 x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
// Poisson via inversion
static int pois(double lam){double L=exp(-lam),p=1;int k=0;do{k++;p*=(rnd()>>11)*0x1.0p-53;}while(p>L);return k-1;}
int main(int c,char**v){double eps=atof(v[1]);long cols=atol(v[2]);seed(atoll(v[3]));int f0=atoi(v[4]);
 double lam=1/(1+eps);double tot[130]={0},hol[130]={0};u128 occ=0;
 for(long s=0;s<cols;s++){int k=pois(lam);for(int i=0;i<k;i++){u128 r=((u128)rnd()<<64)|rnd();if(f0)r|=1;u128 a=~occ&r;if(!a)continue;occ|=a&(~a+1);}
  int q=pop128(occ);tot[q]+=1;if(!(occ&1))hol[q]+=1;occ>>=1;}
 for(int q=0;q<=128;q++)if(tot[q]>0)printf("%d %.6g %.8g\n",q,hol[q]/tot[q],tot[q]/cols);return 0;}
