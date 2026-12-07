# Ribbon construction failure: a (w+1)-state queue chain, its decay rate, prefactor and inversion

Status labels used throughout:

* **PROVED**: an argument is given here.
* **NUMERICALLY EXACT**: an exactly defined object that is evaluated numerically (no approximation beyond floating point and truncation of sums).
* **VERIFIED**: checked against simulation or against the measured tables (`data/TARGETS.md`); the check is stated.
* **HEURISTIC**: a plausible argument that is not a proof.
* **FITTED**: a number obtained by fitting to computed values (it only compresses a table; nothing in the chain is fitted).

Notation: $`w`$ ribbon width, $`m`$ slots, $`n`$ keys, $`n_b=m-w+1`$ start positions,
$`\lambda=n/n_b`$ load per column, $`\varepsilon=m/n-1`$, $`r_b`$ result bits (8 in all comparisons here).
$`\varphi(z)=e^{\lambda(z-1)}`$.
Rows are processed in order of their start position. This does not change the event: failure (an inconsistent dependency) is a property of the key set, not of the insertion order.

---

## 1. Reduction to a one-dimensional chain

Let $`Q_t`$ be the number of rows with start $`\le t`$ minus the rank of those rows restricted to columns $`[0,t)`$.
Equivalently, $`Q_t`$ is the dimension of the *pending space*
$`V_t=\{\text{combinations of rows with start}\le t \text{ that vanish on columns} <t\}`$.

**Lemma 1 (PROVED).** $`\operatorname{supp}(V_t)\subseteq[t,\,t+w-1]`$.
Every row has support $`\le s+w-1\le t+w-1`$.

**Lemma 2, the kill probability (PROVED).** A new row with start $`t`$ is dependent on the earlier rows iff it lies in $`V_t`$, and it is independent of $`V_t`$. Hence:

* uniform coefficients: $`\Pr[\text{dependent}\mid\text{past}]=2^{Q_t-w}`$, exactly;
* first coefficient forced to 1 (RocksDB's default): $`\Pr=|V_t\cap\{x_t=1\}|/2^{w-1}`$. This is $`2^{Q-w}`$ if $`V_t`$ contains a vector with $`x_t=1`$ and $`0`$ otherwise. For the *first* row arriving in column $`t`$ the condition holds with probability $`1-2^{-Q}`$, which gives $`(2^{Q}-1)\,2^{-w}`$; for every later row in the same column it holds with probability 1, giving $`2^{Q-w}`$.
* A dependent row is fatal with probability $`1-2^{-r_b}`$ (the result bits can agree by chance). Otherwise it is harmless and $`Q`$ does not change.

**Lemma 3, empty columns (PROVED).** Condition on the entries in columns $`<t`$. Then column $`t`$ stays unpivoted with probability exactly $`2^{-Q_t}`$ for uniform coefficients, and with probability $`\mathbf 1[N_t=0]\,2^{-Q_t}`$ when the first coefficient is forced ($`N_t`$ = rows starting at $`t`$).
*Proof.* $`Q_t`$ and the kernel $`K`$ of "restrict to columns $`<t`$" are determined by the columns $`<t`$. Column $`t`$ is unpivoted iff its entries are orthogonal to $`K`$. Those entries are i.i.d. uniform for live rows (window containing $`t`$) and independent of the past. A kernel vector supported only on dead rows would be a dependency, so with no failure so far $`K`$ projects onto the live coordinates with full dimension $`Q_t`$, giving $`2^{-Q_t}`$. With a forced first bit, any row starting at $`t`$ has entry 1 in column $`t`$. $`\square`$

**The chain.** In each column, $`N\sim\text{Poisson}(\lambda)`$ rows arrive; each is killed with the Lemma 2 probability, otherwise $`Q\to Q+1`$; then $`Q\to Q-1`$ unless the column is empty (Lemma 3). The state space is $`\{0,\dots,w\}`$, so one column is a $`(w+1)\times(w+1)`$ matrix and $`m`$ columns are a matrix power. There are no fitted parameters.

*What is and is not proved.* Lemma 2 is exact in the *row* order, Lemma 3 is exact conditional on the *columns* $`<t`$. "No failure so far" is not determined by the columns $`<t`$ (it depends on entries in columns $`\ge t`$), so composing the two lemmas into a Markov chain is **not proved**. The error is of second order in the failure probability and was only checked numerically:

* VERIFIED (`results/lawtest_summary.txt`, `data/lawtest/`): on the bit-exact RocksDB reimplementation, with $`w=32,64`$, $`m=2^{12}`$, four values of $`n`$ chosen so that 7–78% of builds survive, 10–20 thousand builds each, the kill frequencies (first and later arrivals, binned by $`Q`$) and the empty-column frequencies (binned by $`Q`$ and by whether $`Q`$ rose, stayed, or fell since the previous column) match Lemmas 2 and 3: $`\chi^2`$ $`p`$-values 0.09–0.86 (kill) and 0.11–0.95 (empty), largest $`|z|=3.1`$ over several hundred bins, zero empty columns when a row arrived. No dependence on the previous column was detected.
* VERIFIED (`results/markov_cmp.txt`): the chain reproduces the *failure probability* of the bit-exact simulator at 25 points ($`w=16,32,64,128`$, $`m=2^{10}`$ and $`2^{12}`$, $`P`$ from 0.001 to 0.5, 0.4–3 million builds per point, 7.4 million distinct builds): $`|z|\le2.3`$ everywhere, $`\sum z^2=23.7`$ for 25 points; mean $`|\text{relative gap}|=0.3\%`$ over the 20 points with $`P\ge0.001`$, at most 1.4%.
  Two chain implementations were used (`code/rchain2.py` and the independently written `code/mychain.py`); they agree to $`10^{-14}`$ under Poisson column counts (checked in our verification runs; no output file in this repo records that comparison).

This chain is the coin-flipping Robin Hood / M/D/1 coupling of Dietzfelbinger–Walzer (ESA 2019) with two additions that make it an equality rather than a bound: the empty-column law $`2^{-Q}`$ and the forced-first-bit kill law.

## 2. The rate, and the $`\ln 2`$ cap

**Bulk.** For large $`Q`$ an empty column has probability $`2^{-Q}\approx 0`$, so each column changes $`Q`$ by $`N-1`$. The stationary tail is $`\pi(k)\sim A e^{-\theta k}`$, where $`\theta`$ is the Lundberg root

```math
\lambda\,(e^{\theta}-1)=\theta,\qquad \theta = 2\varepsilon-\tfrac43\varepsilon^2+O(\varepsilon^3)\quad(\lambda=1/(1+\varepsilon)).
```

(Check: $`e^\theta-1=\theta(1+\varepsilon)`$ gives $`\theta/2+\theta^2/6=\varepsilon+\dots`$, so $`\theta=2\varepsilon-\theta^2/3`$, i.e. $`2\varepsilon-\tfrac43\varepsilon^2`$.)
The decay rate of the failure rate in $`w`$ is $`\theta`$, not $`2\varepsilon`$: the two differ by 7% at $`\varepsilon=0.1`$ ($`\theta=0.187`$ vs $`0.2`$) and by 15% at $`\theta=0.4`$ ($`2\varepsilon=0.459`$); see `figures/fig2_decay_rate.png`, `data/decay_fit.json`.

**Exact stationary law (PROVED, given the chain).** Let $`P(z)=\mathbb E z^{Q}`$ at column starts, ignoring kills.

* Uniform coefficients: $`zP(z)=P(z)\varphi(z)-(1-z)\,\varphi(z/2)\,P(z/2)`$, so $`P(z)=P(0)\prod_{j\ge0}F(z/2^j)`$ with $`F(x)=\dfrac{(1-x)\varphi(x/2)}{\varphi(x)-x}`$.
* **Forced first bit (RocksDB):** $`zP(z)=P(z)\varphi(z)-e^{-\lambda}(1-z)\,P(z/2)`$, so $`F(x)=\dfrac{e^{-\lambda}(1-x)}{\varphi(x)-x}`$.

In both cases $`P(1)=1`$ fixes the normalisation, with $`F(1)=\varphi(1/2)/(1-\lambda)`$ (uniform) or $`e^{-\lambda}/(1-\lambda)`$ (forced).

**Kills.** For uniform coefficients, an arrival at height $`Q`$ kills with probability $`2^{Q-w}`$, and the $`j`$-th arrival of a column sees height $`Q+j-1`$, so the expected kill mass per column is $`2^{-w}\,\mathbb E[2^Q(2^N-1)]=2^{-w}(e^{\lambda}-1)P(2)`$. With the forced first bit the first arrival uses $`(2^Q-1)2^{-w}`$ instead of $`2^{Q-w}`$, which removes $`2^{-w}\Pr[N\ge1]`$:

* **$`\theta>\ln 2`$:** $`P(2)`$ is finite, kills sit at typical $`Q`$ and are isolated, and the cluster rate per column is

  * uniform: $`r=2^{-w}(e^{\lambda}-1)\,P_{u}(2)`$
  * **forced first bit:** $`r=2^{-w}\big[(e^{\lambda}-1)\,P_{f}(2)-(1-e^{-\lambda})\big]`$

  with $`P_u`$, $`P_f`$ the two stationary laws above. **The uniform formula must not be used for RocksDB's forced-first-bit setting:** it overstates the true rate by a factor 2.2–2.9. VERIFIED against the chain (`results/above_ln2.txt`, ratio chain / formula):

  | $`\theta`$ | $`w=16`$ | $`w=20`$ | $`w=24`$ |
  |---|---|---|---|
  | 0.9 | 0.891 | 0.952 | 0.979 |
  | 1.0 | 0.962 | 0.989 | 0.997 |
  | 1.2 | 0.995 | 0.9993 | 0.9999 |
  | 1.5 | 0.9995 | 0.99996 | 0.999998 |

  (forced formula, first-bit-forced chain). The formula is an asymptotic statement for isolated kills: it is within 0.1% for $`\theta\ge1.2`$, $`w\ge20`$, and loses accuracy when $`w`$ is small and $`\theta`$ is close to $`\ln 2`$. The uniform formula against the uniform chain has the same pattern (0.877 to 0.999997 over the same grid).
* **$`\theta<\ln 2`$:** $`P(2)=\infty`$. The kills are dominated by $`Q\approx w`$ and the rate is $`\theta`$.

So the decay rate is $`\min(\theta,\ln 2)`$. The $`\ln 2`$ is the fair coin at each column. Near $`\theta\approx\ln 2`$ the two terms are comparable; at $`w=17`$–$`29`$ this is the smooth bend in `figures/fig2_decay_rate.png`. Measured decay rates (queue model, `data/decay_fit.json`, $`w`$ up to 248) match $`\theta`$ to within 1.5% (all $`|z|\le1.2`$) for $`0.07\le\theta\le0.5`$; at $`\theta=0.04`$ the measurement is 4.3% high (3.5 s.e., $`w=75`$–$`248`$, so $`e^{-\theta w}`$ corrections are not negligible). For $`0.6\le\theta\le0.8`$ the measured rate is 3–7% *below* $`\min(\theta,\ln 2)`$ (0.578, 0.643, 0.659 against 0.600, 0.693, 0.693), and at $`\theta=1`$ it is 0.718 $`\pm`$ 0.022 against 0.693. The crossover is smooth at the small widths ($`w=17`$–$`29`$) that this regime needs, so $`\min(\theta,\ln2)`$ is the asymptotic shape, not a sharp kink.

## 3. The prefactor $`G(\theta)`$ for $`\theta<\ln 2`$

```math
r=\tfrac{\theta^2}{2}\,G(\theta)\,e^{-\theta w}\,\bigl(1+O(e^{-\theta w})\bigr)
```

* **$`G(0)=1`$ (HEURISTIC, diffusion limit; NUMERICAL support).** With a reflecting bottom and an absorbing top at $`w`$ the stationary density $`2\mu e^{-2\mu x}`$ gives flux $`\mu\theta e^{-\theta w}=(\theta^2/2)e^{-\theta w}`$ with $`\mu=\theta/2`$. Numerically, a quadratic through the forced-first-bit chain's $`G`$ at $`\theta=0.02,0.05,0.1`$ extrapolates to $`G(0)=1.0014`$ (`results/gcheck.txt`). (A value near 1.1 seen at small $`\theta`$ in earlier numerics is $`G(0.02)`$, not the limit.)
* **Structure (NUMERICALLY EXACT).** $`G=a(\theta)\,k(\theta)`$. $`a=A/\theta`$ is in closed form from the product formula for $`P`$. $`k`$ is the top boundary layer: a walk with kill probability $`2^{-y}`$ per arrival at $`y=w-Q`$ free slots, solved as a $`(w+1)`$-state linear system (`code/gtab.py`). The $`1/(2-e^{\theta})`$-type pole in $`k`$ is the sum $`\sum_j (e^\theta/2)^j`$ over the last $`j`$ free slots. No closed form for $`k`$ is known.
* **Forcing the first bit is worth exactly one coefficient bit (NUMERICALLY EXACT, 4 digits):**
  $`G_{\rm forced}(\theta)=e^{-\theta}\,G_{\rm uniform}(\theta)`$, i.e. $`r_{\rm forced}(w)=r_{\rm uniform}(w+1)`$ (`results/gcheck.txt`; no analytic reason is known).
* **Compact fit (FITTED, within 0.45% of the chain for $`\theta\le0.4`$):**

```math
G_{\rm forced}(\theta)\approx \frac{\exp(3.232\,\theta-2.4\,\theta^2+2\,\theta^3)}{2-e^{\theta}}
```

| $`\theta`$ | $`G_{\rm uniform}`$ (chain) | $`G_{\rm forced}`$ (chain) | $`G_{\rm forced}`$ (fit) | queue-model measurement |
|---|---|---|---|---|
| 0.02 | 1.1096 | 1.0876 | 1.0877 | |
| 0.05 | 1.2947 | 1.2315 | 1.2318 | |
| 0.10 | 1.6693 | 1.5105 | 1.5103 | 1.567 |
| 0.20 | 2.7700 | 2.2679 | 2.2629 | 2.193 |
| 0.30 | 4.6762 | 3.4642 | 3.4493 | 3.633 |
| 0.40 | 8.3012 | 5.5645 | 5.5496 | 5.725 |

The fit is only a compact stand-in for the chain's $`G`$. Everything below that is labelled "closed form" uses it; the chain itself does not.

## 4. Finite $`m`$, fixed $`n`$, and the inversion

```math
P_{\rm fail}=1-e^{-\Lambda},\qquad \Lambda\approx (n_b-B)\,r\,(1-2^{-r_b})\,e^{-a^2/(2n)}+\text{(smash edge terms)}.
```

* **Fixed $`n`$ matters (VERIFIED, `results/fixed_n_effect.txt`).** With a fixed number of keys the column counts are multinomial, not independent Poisson. The chain handles this exactly with a contour integral, $`[z^n]\,\mathbb E[\text{survive}\cdot z^{N}]\,/\,[z^n]e^{n(z-1)}`$. Treating columns as independent Poisson overstates the failure *rate*, and the overstatement grows as $`\delta`$ shrinks: $`\Lambda_{\rm fixed}/\Lambda_{\rm Poisson}`$ is 0.96 at $`P\approx0.5`$ and **0.77 at $`P\approx0.03`$** ($`w=128`$, $`m=2^{16}`$), and 0.94 at $`P\approx0.05`$ ($`w=64`$, $`m=2^{16}`$). The Gaussian factor $`e^{-a^2/2n}`$ above, with $`a=d\ln\Lambda/d\ln\lambda`$, is the closed-form version of this correction.
* **Start-up deficit** $`B\approx 2w/\theta-4/\theta^2`$ slots (HEURISTIC, diffusion): the queue starts empty and an excursion to $`w`$ needs about $`w/\varepsilon`$ columns.
* **Smash** only changes $`O(w)`$ edge columns; its effect is $`O(1/m)`$ relative.
* **Closed-form inversion (bulk only, HEURISTIC + FITTED $`G`$).** Put $`L=-\ln(1-\delta)`$, $`u=\theta w`$. Solving $`n_b\,\tfrac{\theta^2}{2}G\,e^{-\theta w}(1-2^{-r_b})=L`$ gives

```math
u=-2\,W_{-1}\!\Bigl(-w\sqrt{\tfrac{L}{2\,n_b\,G(\theta)\,(1-2^{-r_b})}}\Bigr),\qquad \theta=u/w,\qquad \varepsilon^*=\frac{m}{\lambda\,n_b}-1,\quad \lambda=\frac{\theta}{e^{\theta}-1},
```

  iterating once or twice in $`G(\theta)`$ (`code/closed2.py`, function `eps_star_lambertw`).

**Scorecard** (percentage of the measured 95% intervals in `data/TARGETS.md`; "strict" = predicted $`\varepsilon^*`$ inside the interval; "widened" = the interval widened by one key, or by 0.005 pp for the closed form):

| Method | Cells | Inside | Where |
|---|---|---|---|
| Chain, Table B ($`P_{\rm fail}`$ at RocksDB's own $`n`$; $`w\in\{64,128\}`$, $`m\ge2^{14}`$, $`\delta\in\{0.5,0.05,0.001\}`$) | 78 | **74** (measured 95% interval contains the chain) | `results/tableB.txt` |
| Chain, Table A, $`m\ge2^{14}`$, random subset (seed 7) | 48 | **45 strict, 47 widened** | `results/scoreA_subset.txt` |
| Chain, Table A, $`m<2^{14}`$, same subset | 24 | 18 strict, 24 widened | `results/scoreA_subset.txt` |
| Closed form (with edge terms), $`w\in\{64,128\}`$, $`m\ge2^{20}`$ | 54 | **53 strict, 54 widened**; max deviation 0.415 pp | `results/closed2.txt` |
| Closed form, $`m\ge2^{18}`$ / $`m\ge2^{17}`$ / $`m\ge2^{14}`$ | 74 / 94 / 166 | 70 / 87 / **120** strict (71 / 88 / 122 widened); max deviation 1.04 pp at $`m\ge2^{14}`$ | `results/closed2.txt` |
| Pure Lambert-W form (bulk only), smash off, $`m\ge2^{20}`$ | 28 | 26 strict; max deviation 0.26 pp | `results/closed2.txt` |

The $`m\ge2^{20}`$ cells have only 200–2000 simulated builds (48 at $`2^{26}`$), so their intervals are wide and a good score there is a weak test. The closed form is a large-$`m`$ tool: below $`2^{17}`$ use the chain. At small $`m`$ the intervals are a few keys wide, so "widened by one key" is lenient; the strict count is the honest one. The subset scores are a random sample (seed 7) of the full grid; the full 692-cell chain run (hours of CPU) is `./reproduce.sh --full`.

**Cost per doubling, and why $`1/(2w)`$ looked right (HEURISTIC, leading terms).** Hold $`\delta`$ fixed. The threshold condition is $`\ln n_b+\ln(\theta^2G/2)-\theta w=\ln L`$, so
$`\ln m = f(\varepsilon)+\text{const}`$ with $`f=\theta w-\ln(\theta^2G)`$, and

```math
\frac{d\varepsilon^*}{d\log_2 m}=\frac{\ln 2}{\,w\,|d\theta/d\varepsilon|-d\ln(\theta^2G)/d\varepsilon\,}\;\approx\;\frac{\ln 2}{2w(1-\tfrac43\varepsilon)-2/\varepsilon-\cdots}.
```

This equals $`\tfrac1{2w}`$ exactly when $`2/\varepsilon=2w(1-\ln 2)`$ (leading order), i.e. at $`\varepsilon w=1/(1-\ln2)\approx3.26`$. In the plotted range $`\varepsilon w`$ goes from 1.4 to 9.6 ($`m\ge2^{14}`$), so $`1/(2w)`$ is a fair rule of thumb only in the middle: from the closed form, $`2w\times`$(cost per doubling) is 0.89–0.98 at $`w=128`$ and 1.01–1.09 at $`w=64`$ for $`m=2^{20}\ldots2^{28}`$ (`results/extrapolate.txt`). The closed form gives 0.35–0.38 pp per doubling at $`w=128`$ and 0.79–0.85 pp at $`w=64`$, against RocksDB's `GetFactorPerPow2` of 0.38 and 0.83 pp.

**Extrapolation beyond the measured range (not measured).** At $`m=2^{30}`$ the closed form is 0.15–0.55 pp below RocksDB's linear `GetFactorForLarge` extrapolation ($`w\in\{64,128\}`$, $`\delta\in\{0.5,0.05,0.001\}`$, smash on/off; `results/extrapolate.txt`). The simulations stop at $`2^{26}`$.

## 5. An open observation about the homogeneous filter's "$`-8`$"

RocksDB subtracts 8 keys from the homogeneous filter's budget (`GetNumToAdd`, with a comment that the complete explanation is not known). A homogeneous filter's false-positive rate is about $`2^{-r_b}+p_{\rm span}`$, where $`p_{\rm span}`$ is the probability that a random query row lies in the row space (Lemma 2 applied to a query). At small $`m`$ this is dominated by the end of the band: the last $`w-1`$ columns get no starts, so the window there is nearly full. Measured with `code/homog.c` ($`w=128`$, no smash, $`m=1024`$, $`n=1001`$ (the count in RocksDB's 1-in-20 table) minus $`k`$ keys; 4000 builds $`\times`$ 2000 random queries each; `results/homog_m1024.txt`):

| keys removed | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 16 | 24 |
|---|---|---|---|---|---|---|---|---|---|
| $`p_{\rm span}`$ (%) | 2.76 | 1.70 | 1.05 | 0.75 | 0.52 | 0.30 | 0.18 | 0.06 | 0.009 |

Dependent rows are dropped during the build, as a homogeneous filter does. The excess falls by a factor of about 1.6 per two keys removed (a factor of two per roughly three keys). It is the right size for an offset of order 8 against $`2^{-8}=0.39\%`$ (reached near $`k\approx9`$), but we only tested $`w=128`$, $`m=1024`$, and did not reproduce RocksDB's own tuning criterion, so whether this is what the $`-8`$ compensates for is **open**. At $`m=16384`$ the effect is too small for these sample sizes to resolve.

## Not proved / open

* The Markov property of the chain is not proved (§1); it is verified numerically to the precision stated there.
* $`k(\theta)`$, the top part of $`G`$, has no closed form; the compact $`G`$ above is a fit.
* $`G(0)=1`$ is a diffusion-limit argument plus numerical extrapolation, and the factor $`e^{-\theta}`$ for the forced first bit is numerical.
* The edge terms ($`B`$, smash) in the closed form are rough for $`m<2^{18}`$; use the chain there.
* The "$`-8`$" (§5).
* Fixed-$`n`$ correction in the closed form is a Gaussian approximation; the chain's contour integral is the exact version.
