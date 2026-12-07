#!/usr/bin/env bash
# Bit-for-bit check: RocksDB's real StandardBanding (util/ribbon_impl.h, ribbon_alg.h) vs our reimplementation common.h.
# Fetches a sparse clone of facebook/rocksdb at the pinned commit into ./rocksdb_src (not vendored in this repo).
set -euo pipefail
cd "$(dirname "$0")"
COMMIT=2cf19e0439fad5e991726609241e536a6f92d315
if [ ! -d rocksdb_src/util ]; then
  git clone --quiet --filter=blob:none --no-checkout https://github.com/facebook/rocksdb rocksdb_src
  git -C rocksdb_src sparse-checkout set include memory monitoring port test_util util
  git -C rocksdb_src checkout --quiet "$COMMIT"
fi
g++ -std=c++17 -O2 -DROCKSDB_PLATFORM_POSIX -DOS_LINUX -DHAVE_UINT128_EXTENSION \
    -Irocksdb_src -Irocksdb_src/include real_vs_reimpl.cc -o real_vs_reimpl
./real_vs_reimpl      # prints "TOTAL mismatching trials: 0" when the reimplementation is bit-exact
