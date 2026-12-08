#!/usr/bin/env bash
# One command to re-derive every number and figure in the README from the data in this repo.
#   ./reproduce.sh          quick (~10 min on 8 cores): all scoring, Markov check, laws, figures, bit-exact check vs RocksDB
#   ./reproduce.sh --full   also re-scores ALL 692 Table-A cells with the chain (hours), regenerates the decay fits and
#                           re-simulates nothing (raw simulation data are in data/raw; see code/README.md to regenerate them)
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # we parallelise with processes
PROCS=${PROCS:-$(nproc)}; export PROCS
mkdir -p results
echo "== build C/C++ tools"
( cd code
  g++ -O2 -fopenmp -std=c++17 lawtest.cc -o lawtest
  g++ -O2 -fopenmp -std=c++17 sim_addtillfail.cc -o sim_addtillfail
  g++ -O2 -fopenmp -std=c++17 qmodel.cc -o qmodel )
echo "== 1. bit-exact check against RocksDB's real headers (needs network + git)"
code/check_vs_rocksdb.sh | tee results/bitexact_check.txt | tail -1
echo "== 2. Table B: chain vs measured P_fail at RocksDB's own n"
python3 code/tableB.py | tee results/tableB.txt | tail -1
echo "== 3. Table A subset (72 cells, seed 7) scored with the chain"
python3 code/runA2.py --procs "$PROCS" && python3 code/score.py results/chainA.pkl | tee results/scoreA_subset.txt | tail -2
echo "== 4. closed form (+ Lambert-W form) vs Table A"
python3 code/closed2.py | tee results/closed2.txt
echo "== 5. Markov check: independent chain implementation vs 25 simulated points"
python3 code/markov_cmp.py | tee results/markov_cmp.txt | tail -1
echo "== 6. exact transition laws on the bit-exact simulator (Lemmas 2 and 3), summary of data/lawtest"
python3 code/sumlaw.py > results/lawtest_summary.txt && cat results/lawtest_summary.txt | rg -c "kill law" >/dev/null && echo "   see results/lawtest_summary.txt"
echo "== 7. G(theta), forced-bit factor, above-ln2 prefactor, fixed-n effect, 2^30 extrapolation"
python3 code/gcheck.py > results/gcheck.txt
python3 code/above_ln2.py > results/above_ln2.txt
python3 code/fixed_n_effect.py > results/fixed_n_effect.txt
python3 code/extrapolate.py > results/extrapolate.txt
echo "== 8. large filters (2^27..2^30): score the measured N in data/large against chain / closed form / RocksDB"
python3 code/large_m.py --procs "$PROCS" --reuse-curves > /dev/null && python3 code/make_fig3.py > /dev/null && echo "   see results/large_m.txt"
echo "== 9. chain curves and figures"
python3 code/chain_curves.py && python3 code/make_figures.py > /dev/null
if [ "${1:-}" = "--full" ]; then
  echo "== full: all 692 Table-A cells"; python3 code/runA2.py --full --procs "$PROCS" --out results/chainA_full.pkl
  python3 code/score.py results/chainA_full.pkl | tee results/scoreA_full.txt | tail -2
fi
echo "done. Numbers quoted in README.md are in results/*.txt"
