# ribbon-filter-markov-chain

**A zero-fit (w+1)-state Markov chain predicts the construction-failure overhead of RocksDB's standard Ribbon filter. It matches the hand-tuned `ribbon_config` tables and a bit-exact reimplementation of RocksDB's banding.**
The chain is numerically exact; its Markov property is *numerically verified, not proved*. By [Erwin Pawliczek](https://github.com/ErwinPawliczek).

![A zero-fit Markov chain reproduces RocksDB's Ribbon overhead tables](figures/fig1_chain_vs_rocksdb.png)

## Why this exists

RocksDB's Ribbon filter (`ribbon_config.cc`) stores how many extra slots a filter needs to build successfully with a given failure chance.
Those numbers are **hand-tuned tables** (`kOneIn2`, `kOneIn20`, `kOneIn1000`, `GetFactorPerPow2`, `GetFactorForLarge`), and the Ribbon paper itself says there is no formula for them.
This repo gives a model for them: a parameter-free Markov chain that says how many slots are needed.

## The model in one paragraph

Standard Ribbon bands the keys into a banded GF(2) system and solves it by on-the-fly Gaussian elimination.
Track one number $`Q`$ as the columns are processed left to right: the number of "pending" rows that have not yet found a pivot.
Every column step has two ingredients. A new row is *dependent* (and fatal, unless its result bits happen to agree) with probability $`2^{Q-w}`$; with RocksDB's forced first coefficient bit, the *first* row in a column instead uses $`(2^Q-1)\,2^{-w}`$. And a column stays empty, so the queue does not advance, with probability $`2^{-Q}`$. Both are elementary counting arguments. Putting them together over $`Q\in\{0,\dots,w\}`$ gives a $`(w+1)\times(w+1)`$ transition matrix per column, and a matrix power over the $`m`$ columns gives the failure probability. Keys are added until the first failure, so $`P_{\rm fail}(n)=P(N<n)`$ and $`\varepsilon^*=m/n^*(\delta)-1`$ is the overhead at failure chance $`\delta`$.

Composing the two ingredients across the two different information sets is **not proved** to be Markovian. It is **verified numerically**:
on the bit-exact reimplementation of RocksDB's banding, the kill and empty-column frequencies follow the two laws ($`\chi^2`$ $`p`$-values 0.09–0.95, `results/lawtest_summary.txt`), and the chain reproduces the simulated failure probability at 25 points covering $`P`$ from 0.001 to 0.5, with $`|z|\le2.3`$ and a mean absolute relative gap of 0.3% over the 20 points with $`P\ge0.001`$ (`results/markov_cmp.txt`).

## The decay rate

The failure rate per column decays in $`w`$ with rate
```math
\kappa=\min(\theta,\ln 2),\qquad \lambda(e^{\theta}-1)=\theta,\qquad \theta=2\varepsilon-\tfrac43\varepsilon^2+\dots
```
where $`\theta`$ is the Lundberg root of the queue. $`\ln 2`$ is the fair coin flipped at each column, and it caps the rate for large overhead.
At small to moderate $`w`$ the crossover is **smooth**: this is the asymptotic shape, not a sharp kink. Measured decay rates (queue model, `data/decay_fit.json`) match $`\theta`$ within 1.5% for $`0.07\le\theta\le0.5`$, are 3–7% *below* $`\min(\theta,\ln 2)`$ for $`0.6\le\theta\le0.8`$, and are 0.718 $`\pm`$ 0.022 at $`\theta=1`$ (against $`\ln 2=0.693`$).
The naive estimate $`2\varepsilon`$ is already 7% too high at $`\varepsilon=0.1`$ and 15% too high at $`\theta=0.4`$.

![The decay rate is θ, not 2ε, and it saturates at ln 2](figures/fig2_decay_rate.png)

## A closed form for large filters

For $`m\ge2^{20}`$ the overhead has a Lambert-W closed form (bulk only; uses a fitted prefactor $`G(\theta)`$, see [`DERIVATION.md` §4](DERIVATION.md)):
```math
\theta w=-2\,W_{-1}\!\Bigl(-w\sqrt{\tfrac{L}{2\,n_b\,G(\theta)\,(1-2^{-r_b})}}\Bigr),\qquad L=-\ln(1-\delta),\qquad \lambda=\frac{\theta}{e^{\theta}-1}.
```
The overhead cost per doubling of $`m`$ is $`\ln 2\big/\big(w\,|d\theta/d\varepsilon|-d\ln(\theta^2G)/d\varepsilon\big)`$. It equals the rule of thumb $`1/(2w)`$ only where $`\varepsilon w\approx1/(1-\ln 2)\approx3.26`$. Over the plotted range $`\varepsilon w`$ goes from 1.4 to 9.6, so $`1/(2w)`$ only looks right in the middle. From the closed form, $`2w\times`$ (cost per doubling) is 0.89–0.98 at $`w=128`$ and 1.01–1.09 at $`w=64`$ for $`m=2^{20}\ldots2^{28}`$ (`results/extrapolate.txt`).

## Large filters

RocksDB's header says "Look-up tables are required because we don't have good formulas" (`util/ribbon_config.h`). Beyond the tables (m > 2^17) it uses a straight line, `GetFactorForLarge`: overhead grows by a fixed 0.0038 (w = 128) or 0.0083 (w = 64) per doubling. We ran the bit-exact simulator out to m = 2^30 slots (1130 add-till-failure trials, smash off) and compared the measured overhead $`\varepsilon^*`$ with the zero-fit chain, the closed form and RocksDB's own configured overhead (computed with the real `ribbon_config.cc` @2cf19e04). Raw data: [`data/large/`](data/large/); numbers: [`results/large_m.txt`](results/large_m.txt).

![Measured overhead up to 2^30 slots vs chain, closed form and RocksDB's rule](figures/fig3_large_filters.png)

$`\varepsilon^*`$ in percent, with the measured 95% interval. \* = inside that interval.

| w | m | trials | target | measured | chain | closed form | RocksDB rule |
|---|---|---|---|---|---|---|---|
| 128 | 2^27 | 300 | 50% | 5.886 [5.824, 5.975] | 5.883\* | 5.881\* | 5.981 |
| 128 | 2^28 | 200 | 50% | 6.228 [6.126, 6.342] | 6.234\* | 6.232\* | 6.361 |
| 128 | 2^29 | 120 | 50% | 6.656 [6.547, 6.815] | 6.584\* | 6.582\* | 6.741\* |
| 128 | 2^30 | 160 | 50% | 6.936 [6.849, 7.082] | 6.932\* | 6.930\* | 7.121 |
| 128 | 2^27 | 300 | 5% | 7.230 [7.035, 7.662] | 7.195\* | 7.193\* | 7.409\* |
| 128 | 2^28 | 200 | 5% | 7.466 [7.258, 7.847] | 7.542\* | 7.540\* | 7.789\* |
| 128 | 2^29 | 120 | 5% | 7.643 [7.506, 8.281] | 7.888\* | 7.887\* | 8.169\* |
| 128 | 2^30 | 160 | 5% | 7.910 [7.778, 8.634] | 8.235\* | 8.233\* | 8.549\* |
| 64 | 2^28 | 200 | 50% | 14.965 [14.837, 15.222] | 15.138\* | 15.131\* | 15.447 |
| 64 | 2^29 | 120 | 50% | 15.941 [15.683, 16.405] | 15.935\* | 15.928\* | 16.277\* |
| 64 | 2^30 | 30 | 50% | 17.253 [16.946, 17.796] | 16.736 | 16.728 | 17.107\* |
| 64 | 2^28 | 200 | 5% | 17.564 [17.205, 18.666] | 18.151\* | 18.144\* | 18.527\* |
| 64 | 2^29 | 120 | 5% | 18.859 [18.150, 19.394] | 18.963\* | 18.956\* | 19.357\* |

* **The chain holds up to 2^30.** It is inside the measured interval in 12 of the 13 rows (and the closed form in the same 12). The one miss is w = 64, m = 2^30, 50%: only 30 trials, and the measured median sits above both the chain and RocksDB's rule. With so few trials we treat that point as **unresolved**, not as evidence against the chain.
* **RocksDB's straight-line rule runs slightly high.** At the 50% target it is above the measured interval at w = 128 for m = 2^27, 2^28 and 2^30, and at w = 64 for 2^28. Pooled over all large sizes, builds at RocksDB's configured number of keys failed 332/780 = 42.6% [39.1%, 46.1%] of the time at w = 128 (kOneIn2 target 50%) and 21/780 = 2.7% [1.7%, 4.1%] at its kOneIn20 target of 5%. The chain predicts 41.3% and 3.1%.
* **Space.** At w = 128, m = 2^30, RocksDB's 50%-target overhead is 7.121% against a measured 6.936% [6.849, 7.082]: about 0.19 pp [0.04, 0.27] of over-allocation, roughly 1.9 MB per billion keys at 8 result bits. At the 5% target the measured interval is wide and contains RocksDB's value, so there is no demonstrated saving there. The practical saving is small; the value of the formula is that it replaces a hand-tuned extrapolation with a derivation that covers any width, size and failure target without new simulations.

## Scorecard

"Strict" = predicted value inside the measured 95% interval. "Widened" = that interval widened by one key (or by 0.005 percentage points for the closed form). Measured data: [`data/TARGETS.md`](data/TARGETS.md).

| Comparison | Cells | Inside |
|---|---|---|
| Chain vs measured $`P_{\rm fail}`$ at RocksDB's own configured $`n`$ (Table B; $`w\in\{64,128\}`$, $`m\ge2^{14}`$) | 78 | **74** |
| Chain vs measured $`\varepsilon^*`$ (Table A, random subset, seed 7), $`m\ge2^{14}`$ | 48 | **45 strict, 47 widened** (9 of these are $`w=16`$ cells with very wide intervals) |
| Same subset, $`m<2^{14}`$ | 24 | 18 strict, 24 widened |
| Closed form (with edge terms), $`w\in\{64,128\}`$, $`m\ge2^{20}`$ | 54 | **53 strict, 54 widened**; max deviation 0.415 pp |
| Same closed form, $`m\ge2^{14}`$ | 166 | 120 strict (122 widened); max deviation 1.04 pp, so use the chain below $`2^{17}`$ |
| Pure Lambert-W form (bulk only), smash off, $`m\ge2^{20}`$ | 28 | 26 strict; max deviation 0.26 pp |
| Bit-exact reimplementation vs RocksDB's real headers | 24 configurations | **0 mismatching trials** |

In fig1, for $`m\ge2^{14}`$ the chain is within 0.17 percentage points of the simulation at every plotted point (`results/fig_stats.txt`). The large-$`m`$ cells have only 200–2000 simulated builds, so their intervals are wide.

## Honest limits

* **Not proved.** The Markov property is a numerical statement (above). The exactness of the lemmas is for each ingredient, not for their composition.
* **No closed form for the top of $`G(\theta)`$.** $`G`$ splits into a closed-form part and a boundary-layer part that is solved numerically; the compact expression for $`G`$ is a fit (within 0.45% of the chain for $`\theta\le0.4`$). The chain itself has no fitted parameters.
* **Practical gain is small.** The simulations now reach $`2^{30}`$ (see [Large filters](#large-filters)). At w = 128, m = 2^30 the measured 50%-target overhead is 0.19 pp [0.04, 0.27] below RocksDB's linear `GetFactorForLarge` rule (about 1.9 MB per billion keys at 8 result bits); at the 5% target RocksDB's value is inside the measured interval. One point, w = 64 at 2^30 (30 trials), is unresolved.
* **Fixed $`n`$ vs Poisson.** With a fixed number of keys the columns are multinomial, not independent Poisson. Treating them as Poisson overstates the failure rate, and the overstatement grows as the failure chance shrinks: $`\Lambda_{\rm fixed}/\Lambda_{\rm Poisson}`$ is 0.96 at $`P\approx0.5`$ and 0.77 at $`P\approx0.03`$ ($`w=128`$, $`m=2^{16}`$). The chain handles this exactly through a contour integral (`results/fixed_n_effect.txt`).
* **Small filters.** For $`m<2^{14}`$ and $`w=16`$ the measured intervals are wide, and a strict count there is the honest one.

## Prior work

* Dietzfelbinger–Walzer, *Efficient Gauss elimination for near-quadratic matrices with one short random block per row, with applications*, ESA 2019, [arXiv:1907.04750](https://arxiv.org/abs/1907.04750). The queue / coin-flipping coupling and $`\Theta`$-type bounds.
* Dietzfelbinger–Walzer, *Polynomial time matching for oblivious routing*, SEA 2022 / JACM, [arXiv:2109.01892](https://arxiv.org/abs/2109.01892). Lemmas 6–7: a slot is empty, and an insertion fails, with probability $`\le 2^{-k}`$. This repo's point is that these inequalities hold as equalities with the exact $`Q`$-dependent expressions above.
* *Survey on near-linear time solvers for GF(2) systems* (Ribbon-related), [arXiv:2307.00644](https://arxiv.org/abs/2307.00644).
* Dillinger–Walzer, *Ribbon filter*, [arXiv:2103.02515](https://arxiv.org/abs/2103.02515). Notes that there is no formula for the overhead.

We did not find the equalities, the forced-first-bit law, the closed chain as a predictor, the rate $`\min(\theta,\ln2)`$, the prefactor $`G(\theta)`$ or the fixed-$`n`$ correction in the papers checked. Walzer's thesis was not checked.

## Reproduce

```bash
pip install -r requirements.txt
./reproduce.sh          # quick, ~10 min on 8 cores
./reproduce.sh --full   # adds the full 692-cell chain run (hours)
```
Every number quoted above is in [`results/`](results/); [`code/README.md`](code/README.md) explains each script. The bit-exact check needs `git` and network access (it sparse-clones facebook/rocksdb at a pinned commit; RocksDB sources are not vendored).

## Files

* [`DERIVATION.md`](DERIVATION.md): the derivation, with status labels (proved / numerically exact / verified / heuristic / fitted) and an open-questions list.
* `code/`: chain (`chain.py`, `rchain2.py`, independent `mychain.py`), scoring, figures, bit-exact simulator (`common.h`, `real_vs_reimpl.cc`).
* `data/`: measured targets ([`TARGETS.md`](data/TARGETS.md)), RocksDB table values, decay fits, raw add-till-failure samples (`raw/addtillfail_N.tar.gz`, and `large/` for 2^27–2^30).
* `figures/`: fig1 (above), fig2 and fig3 (large filters).

## Credit and license

The chain, the derivation and the simulations are by **Erwin Pawliczek**.

Code in `code/` is MIT-licensed; the text, data and figures are CC-BY-4.0. See [LICENSE](LICENSE). RocksDB is Apache-2.0/GPL-2.0 dual-licensed; this repo contains only its table values, which are facts, and fetches the sources at run time.
