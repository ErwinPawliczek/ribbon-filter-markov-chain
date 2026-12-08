// Add-till-failure sampler for large m (2^27..2^30) on the bit-exact reimplementation (common_hp.h = ../common.h with
// huge-page allocation). Same key scheme as ../sim_addtillfail.cc. Each finished trial is appended immediately
// (trial index, N, seconds) so partial runs are usable.  usage: sim_large W smash log2m trials seed outfile
#include "common_hp.h"
#include <cstdio>
#include <cstdlib>
#include <omp.h>
template<class CR,bool S> void go(uint32_t m,int trials,uint64_t seed,FILE*f){
  #pragma omp parallel
  { Rib<CR,S> r(m);
    #pragma omp for schedule(dynamic,1)
    for(int t=0;t<trials;t++){ double t0=omp_get_wtime(); r.reset(); uint64_t key=splitmix64(seed*1000003ULL+t)<<20; uint32_t n=0;
      while(r.add(splitmix64(key+n))) n++;
      #pragma omp critical
      { fprintf(f,"%d %u %.1f\n",t,n,omp_get_wtime()-t0); fflush(f); } } }
}
int main(int c,char**v){int W=atoi(v[1]),S=atoi(v[2]),k=atoi(v[3]),T=atoi(v[4]);uint64_t seed=strtoull(v[5],0,10);FILE*f=fopen(v[6],"a");uint32_t m=(uint32_t)(1ull<<k);
 if(k>31){fprintf(stderr,"log2m<=31\n");return 1;}
 if(W==64){S?go<uint64_t,true>(m,T,seed,f):go<uint64_t,false>(m,T,seed,f);}
 else {S?go<u128,true>(m,T,seed,f):go<u128,false>(m,T,seed,f);}
 fclose(f);return 0;}
