// "Fresh-bit queue model" of standard Ribbon banding (no smash), processed column by column.
// Pending rows ordered by deadline (= start + w - 1). At each column every old pending row has an
// independent fair bit; the earliest-deadline row with a 1 becomes the pivot (new arrivals at this column
// always have bit 1 and come last). A pending row whose deadline column passes unserved becomes zero
// -> linear dependence (fatal with prob 1-2^-r).
// Exact for i.i.d. uniform coefficient bits with first bit forced to 1 (see derivation.md).
// usage: qmodel w log2m n trials seed rbits   -> prints fraction of trials with no fatal dependence
//        qmodel w log2m n trials seed rbits D  -> also dumps per-trial number of deaths
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <omp.h>
static inline uint64_t sm(uint64_t&x){uint64_t z=(x+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
int main(int c,char**v){
  int w=atoi(v[1]); int lg=atoi(v[2]); long n=atol(v[3]); int T=atoi(v[4]); uint64_t seed=strtoull(v[5],0,10); int rb=atoi(v[6]);
  long m=1L<<lg; long ns=m-w+1; long succ=0; double deaths_tot=0;
  #pragma omp parallel reduction(+:succ,deaths_tot)
  { std::vector<uint32_t> cnt(ns); std::vector<long> q; q.reserve(1<<16);
    uint64_t rs=seed*0x51ED27ULL+omp_get_thread_num()*0x9E37ULL+12345;
    #pragma omp for schedule(dynamic,1)
    for(int t=0;t<T;t++){
      std::fill(cnt.begin(),cnt.end(),0);
      for(long i=0;i<n;i++){ cnt[(uint64_t)(((unsigned __int128)sm(rs)*ns)>>64)]++; }
      // q holds deadlines in nondecreasing order; head index h
      q.clear(); size_t h=0; long deaths=0, fatal=0; uint64_t bits=0; int nb=0;
      for(long j=0;j<m;j++){
        long a = j<ns? cnt[j]:0;
        size_t old=q.size()-h;
        // find first old row with bit 1
        size_t k=0; bool found=false;
        while(k<old){ if(nb==0){bits=sm(rs);nb=64;} int b=bits&1; bits>>=1; nb--; if(b){found=true;break;} k++; }
        if(found){ // remove element h+k (shift front part right by one)
          for(size_t p=h+k;p>h;p--) q[p]=q[p-1]; h++;
        } else if(a>0){ a--; }
        for(long i=0;i<a;i++) q.push_back(j+w-1);
        while(h<q.size() && q[h]==j){ h++; deaths++; if(rb>=64 || (sm(rs)>>(64-rb))!=0) fatal++; }
        if(h>4096 && h*2>q.size()){ q.erase(q.begin(),q.begin()+h); h=0; }
      }
      deaths_tot+=deaths; if(fatal==0) succ++;
    }
  }
  printf("w=%d m=2^%d n=%ld ovr=%.6f trials=%d P_success=%.6f mean_deaths=%.5f\n",w,lg,n,(double)m/n-1,T,(double)succ/T,deaths_tot/T);
}
