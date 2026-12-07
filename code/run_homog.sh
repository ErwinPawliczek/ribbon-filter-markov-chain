#!/usr/bin/env bash
# Homogeneous-filter observation: p_span = P(random query row lies in the row space) after building w=128 (no smash) with
# n = RocksDB's 1-in-20 count at m=1024 (n=1001) minus k keys.  usage: code/run_homog.sh > results/homog_m1024.txt
cd "$(dirname "$0")"; gcc -O2 -o homog homog.c
for k in 0 2 4 6 8 10 12 16 20 24; do ./homog 1024 $((1001-k)) 4000 2000 $((k+5)) 0; done
