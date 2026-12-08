#!/usr/bin/env bash
# usage: run.sh W smash log2m trials seed threads   -> N_w{W}_s{S}_k{K}.txt (trial N seconds), log_*.txt
cd "$(dirname "$0")"
W=$1 S=$2 K=$3 T=$4 SEED=$5 TH=$6
OMP_NUM_THREADS=$TH nohup nice -n 10 numactl --cpunodebind=1 --preferred=1 ./sim_large $W $S $K $T $SEED N_w${W}_s${S}_k${K}.txt > log_w${W}_s${S}_k${K}.txt 2>&1 &
echo "started w=$W s=$S k=$K T=$T seed=$SEED threads=$TH pid=$!" | tee -a runs.log
