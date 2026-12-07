// Bit-for-bit check: RocksDB's real StandardBanding (headers from facebook/rocksdb@main) vs common.h
#include "util/ribbon_impl.h"
#include "common.h"
#include <cstdio>
#include <cstdlib>
using namespace ROCKSDB_NAMESPACE;
template<class CR, bool SMASH, bool ONE> struct TS {
  using CoeffRow = CR; using ResultRow = uint8_t; using Index = uint32_t; using Hash = uint64_t; using Seed = uint32_t; using Key = uint64_t;
  static constexpr bool kIsFilter = true, kHomogeneous = false, kFirstCoeffAlwaysOne = ONE, kUseSmash = SMASH, kAllowZeroStarts = false;
  static Hash HashFn(const Key& key, uint64_t /*raw_seed*/) { return splitmix64(key); }
};
template<class CR, bool SMASH, bool ONE> int run(uint32_t m, int trials){
  ribbon::StandardBanding<TS<CR,SMASH,ONE>> band;
  Rib<CR,SMASH,ONE> mine(m);
  uint64_t key=12345; int mism=0; double tot=0;
  for(int t=0;t<trials;t++){
    band.Reset(m); mine.reset();
    uint64_t k0=key; uint32_t a=0,b=0;
    for(;;){ if(band.Add(key)) {a++; key++;} else break; }
    key=k0; for(;;){ if(mine.add(splitmix64(key))) {b++; key++;} else break; }
    key++;
    bool same = a==b;
    for(uint32_t i=0;i<m && same;i++) if(band.IsOccupied(i)!=(mine.cr_[i]!=0)) same=false;
    if(!same) mism++; tot+=a;
  }
  printf("W=%zu smash=%d firstone=%d m=%u trials=%d mismatches=%d mean_added=%.2f ovr=%.5f\n",8*sizeof(CR),SMASH,ONE,m,trials,mism,tot/trials,m/(tot/trials));
  return mism;
}
int main(){
  int bad=0;
  for(uint32_t m: {256u,1024u,4096u,65536u}){
    bad+=run<uint64_t,false,true>(m,300); bad+=run<uint64_t,true,true>(m,300);
    bad+=run<Unsigned128,false,true>(m,300); bad+=run<Unsigned128,true,true>(m,300);
    bad+=run<uint32_t,false,true>(m,300); bad+=run<uint64_t,true,false>(m,300);
  }
  printf("TOTAL mismatching trials: %d\n",bad); return bad!=0;
}
