// Add-till-failure sampler using the bit-exact reimplementation (common.h).
// usage: sim W smash log2m trials seed outfile   (writes one N per line)
#include "common.h"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
template<class CR,bool S> void go(uint32_t m,int trials,uint64_t seed,FILE*f){
  std::vector<uint32_t> out(trials);
  #pragma omp parallel
  { Rib<CR,S> r(m);
    #pragma omp for schedule(dynamic,1)
    for(int t=0;t<trials;t++){ r.reset(); uint64_t key=splitmix64(seed*1000003ULL+t)<<20; uint32_t n=0;
      while(r.add(splitmix64(key+n))) n++; out[t]=n; } }
  for(int t=0;t<trials;t++) fprintf(f,"%u\n",out[t]);
}
int main(int c,char**v){int W=atoi(v[1]),S=atoi(v[2]),k=atoi(v[3]),T=atoi(v[4]);uint64_t seed=strtoull(v[5],0,10);FILE*f=fopen(v[6],"w");uint32_t m=1u<<k;
 if(W==16){S?go<uint16_t,true>(m,T,seed,f):go<uint16_t,false>(m,T,seed,f);}
 else if(W==32){S?go<uint32_t,true>(m,T,seed,f):go<uint32_t,false>(m,T,seed,f);}
 else if(W==64){S?go<uint64_t,true>(m,T,seed,f):go<uint64_t,false>(m,T,seed,f);}
 else {S?go<u128,true>(m,T,seed,f):go<u128,false>(m,T,seed,f);}
 fclose(f);return 0;}
