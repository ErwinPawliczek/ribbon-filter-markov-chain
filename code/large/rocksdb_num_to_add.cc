// Build (needs util/ribbon_config.{h,cc}, port/lang.h, include/rocksdb/rocksdb_namespace.h from facebook/rocksdb@2cf19e04 under ./inc):
//   g++ -O2 -std=c++17 -Iinc rocksdb_num_to_add.cc ribbon_config.cc -o cfg && ./cfg > data/large/rocksdb_num_to_add.txt
// Prints RocksDB's configured number of keys for num_slots = 2^k (real ribbon_config.cc @2cf19e04).
#include "util/ribbon_config.h"
#include <cstdio>
using namespace ROCKSDB_NAMESPACE::ribbon;
int main(){
  for(int k=20;k<=31;k++){ uint32_t m=(uint32_t)(1ull<<k);
    printf("%d w128 s0 OneIn20 %u OneIn2 %u OneIn1000 %u | w64 s0 OneIn20 %u OneIn2 %u\n",k,
      BandingConfigHelper1<kOneIn20,128,false,false>::GetNumToAdd(m),
      BandingConfigHelper1<kOneIn2,128,false,false>::GetNumToAdd(m),
      BandingConfigHelper1<kOneIn1000,128,false,false>::GetNumToAdd(m),
      BandingConfigHelper1<kOneIn20,64,false,false>::GetNumToAdd(m),
      BandingConfigHelper1<kOneIn2,64,false,false>::GetNumToAdd(m)); }
}
