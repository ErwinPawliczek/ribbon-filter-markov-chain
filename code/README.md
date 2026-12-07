# code/

Run everything from the repo root with `./reproduce.sh` (or `PROCS=4 ./reproduce.sh` to limit processes). Python scripts use relative repo paths via `paths.py`. Set `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1` if you run them by hand, otherwise BLAS threads oversubscribe (reproduce.sh does this).

## Bit-exact simulator
| file | what |
|---|---|
| `common.h` | reimplementation of RocksDB standard Ribbon banding (forced first coefficient bit, smash, 8-bit result row). |
| `real_vs_reimpl.cc` | compares `common.h` bit for bit with RocksDB's real `StandardBanding`. |
| `check_vs_rocksdb.sh` | sparse-clones facebook/rocksdb at a pinned commit into `code/rocksdb_src/` (not vendored), builds the comparison, runs it. Result: `results/bitexact_check.txt`. |
| `sim_addtillfail.cc` | add-till-failure sampler: `sim W smash log2m trials seed outfile`. Produces `data/markov/*.hist`. |
| `lawtest.cc` | tests the kill law and the empty-column law on the bit-exact simulator; outputs in `data/lawtest/`. |
| `qmodel.cc` | "fresh-bit queue model" used for the decay-rate fits (`data/decay_fit.json`). |
| `homog.c`, `run_homog.sh` | homogeneous-filter observation (`results/homog_m1024.txt`). |
| `coin_sim.c`, `pf.c`, `hole.c` | older exploratory simulators, kept for reference; not used by `reproduce.sh`. |

## Chain and scoring (Python)
| file | what |
|---|---|
| `chain.py`, `theta.py` | one-column transition matrix on $`Q=0..w`$, including the forced first-bit law; Lundberg root. |
| `rchain2.py` | fixed-$`n`$ chain (multinomial via contour integral); `pfail(w,m,n,smash)`. |
| `mychain.py` | independently written chain (full-circle FFT de-Poissonisation), used for the Markov check. |
| `runA2.py`, `score.py` | Table A scoring: subset (seed 7) or `--full` (692 cells, hours). |
| `tableB.py` | Table B: $`P_{\rm fail}`$ at RocksDB's own $`n`$. |
| `closed2.py` | closed form and pure Lambert-W form vs Table A. |
| `markov_cmp.py`, `sumlaw.py` | Markov check; summary of the law tests. |
| `gcheck.py`, `gtab.py`, `above_ln2.py` | prefactor $`G(\theta)`$, forced-bit factor, above-$`\ln2`$ prefactor. |
| `fixed_n_effect.py`, `extrapolate.py` | fixed-$`n`$ vs Poisson; $`2^{30}`$ extrapolation and cost per doubling. |
| `chain_curves.py`, `make_figures.py` | chain curves for fig1; both figures. |
| `targets.py`, `expA.py`, `fitA.py` | build the TARGETS data from raw $`N`$ samples; decay-rate experiment and fit. |
| `smallcurve.py`, `scoresmall.py` | older small-width scripts; not used by `reproduce.sh`. |
