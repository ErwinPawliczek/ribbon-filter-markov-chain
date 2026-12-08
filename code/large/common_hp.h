// Faithful reimplementation of RocksDB StandardHasher + BandingAdd (util/ribbon_impl.h, ribbon_alg.h)
// for filter, non-homogeneous, kFirstCoeffAlwaysOne configurable, ResultRow configurable.
#pragma once
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <sys/mman.h>
// Large-m variant of ../common.h: identical banding logic; only the slot arrays are mmap'ed with transparent huge pages.
static inline void* hp_alloc(size_t b){void*p=mmap(0,b,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0); if(p==MAP_FAILED) return 0; madvise(p,b,MADV_HUGEPAGE); return p;}
static inline void hp_free(void*p,size_t b){munmap(p,b);}
typedef unsigned __int128 u128;
static inline uint64_t splitmix64(uint64_t z){z+=0x9E3779B97F4A7C15ULL;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline uint64_t fastrange64(uint64_t h, uint64_t n){return (uint64_t)(((u128)h*n)>>64);}
static inline uint64_t bswap64(uint64_t x){return __builtin_bswap64(x);}
template<class C> static inline int ctzC(C c){ if(sizeof(C)<=8) return __builtin_ctzll((uint64_t)c); uint64_t lo=(uint64_t)c; return lo?__builtin_ctzll(lo):64+__builtin_ctzll((uint64_t)((u128)c>>64)); }

template<class CoeffRow, bool kUseSmash, bool kFirstCoeffAlwaysOne=true, class ResultRow=uint8_t>
struct Rib {
  static constexpr uint32_t W = 8*sizeof(CoeffRow);
  static constexpr uint64_t kCoeffAndResultFactor=0xc28f82822b650bedULL, kAlt1=0x876f170be4f1fcb9ULL, kAlt2=0xf0433a4aecda4c5fULL, kCoeffXor64=0xc367844a6e52731dULL;
  uint32_t num_slots, num_starts; CoeffRow* cr_; ResultRow* rr_;
  Rib(uint32_t m):num_slots(m),num_starts(m-W+1){cr_=(CoeffRow*)hp_alloc(sizeof(CoeffRow)*(size_t)m); rr_=(ResultRow*)hp_alloc(sizeof(ResultRow)*(size_t)m);}
  ~Rib(){hp_free(cr_,sizeof(CoeffRow)*(size_t)num_slots); hp_free(rr_,sizeof(ResultRow)*(size_t)num_slots);}
  void reset(){memset(cr_,0,sizeof(CoeffRow)*num_slots); memset(rr_,0,sizeof(ResultRow)*num_slots);}
  inline uint32_t start(uint64_t h) const {
    if(kUseSmash){ uint32_t F=W/4,B=W/4; uint32_t s=(uint32_t)fastrange64(h,(uint64_t)num_starts+F+B); s=std::max(s,F); s-=F; s=std::min(s,num_starts-1); return s; }
    return (uint32_t)fastrange64(h,num_starts);
  }
  inline CoeffRow coeff(uint64_t h) const {
    if(kUseSmash){ u128 a=(u128)h*kAlt1, b=(u128)h*kAlt2; CoeffRow cr=(CoeffRow)(b^(a<<64)^(a>>64)); if(kFirstCoeffAlwaysOne) cr|=1; else cr|=(cr==0)?1:0; return cr; }
    uint64_t a=h*kCoeffAndResultFactor; u128 c; if(sizeof(CoeffRow)>8) c=((u128)a<<64)^(u128)(a^kCoeffXor64); else c=a;
    CoeffRow cr=(CoeffRow)c; if(kFirstCoeffAlwaysOne) cr|=1; else cr|=(cr==0)?1:0; return cr;
  }
  inline ResultRow result(uint64_t h) const { uint64_t a=h*kCoeffAndResultFactor; return (ResultRow)bswap64(a); }
  // returns true on success
  inline bool add(uint64_t h){
    uint32_t i=start(h); CoeffRow cr=coeff(h); ResultRow rr=result(h);
    if(!kFirstCoeffAlwaysOne){ int tz=ctzC(cr); i+=tz; cr>>=tz; }
    for(;;){
      CoeffRow c=cr_[i];
      if(c==0){cr_[i]=cr; rr_[i]=rr; return true;}
      cr^=c; rr^=rr_[i];
      if(cr==0) break;
      int tz=ctzC(cr); i+=tz; cr>>=tz;
    }
    return rr==0;
  }
};
