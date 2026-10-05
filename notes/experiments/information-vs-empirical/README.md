<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

# Information-matrix power against empirical power

Can power be computed from the information matrix alone, without fitting any
models? This folder holds the experiments that test it, first on a logistic
regression, where the answer is known, then on the ERGM configurations of the
`small` training preset.

## The two methods

**Empirical power** (`pow_empirical()`): simulate data at the true effect sizes,
fit the model, record whether the Wald test rejects $H_0: \theta_k = 0$ with the
correct sign, and repeat.

**Information-matrix power**: no fitting. Draw setups from the prior, simulate the
model's statistics within each setup, and average their covariance to get the
information per unit, $\bar I$. With $n$ independent units,

$$
\mathrm{SE}_k = \sqrt{[(n \bar I)^{-1}]_{kk}}, \qquad
\lambda_k = |\theta_k| / \mathrm{SE}_k, \qquad
\text{power}_k \approx \Phi(\lambda_k - z_{1-\alpha/2}).
$$

This is power, not coverage: the estimate's sampling distribution is centred at
the true $\theta_k$, and power is the probability that its interval excludes zero.
Only rejections in the correct direction count, matching the empirical labels.

## Logistic regression (`01-logit-power.R`)

$\mathrm{logit}\,P(y=1) = -1 + 0.25 x_1 + 0.15 x_2 + 0 \cdot x_3$, with
$x_1 \sim N(0,1)$, $x_2$ correlated 0.6 with $x_1$, $x_3 \sim \mathrm{Bernoulli}(0.3)$.
40,000 replicates per sample size; information from 200,000 covariate draws with 50
simulated responses each. Simulated and closed-form information agree within 0.8%.
Monte Carlo standard error of the empirical power: 0.001 to 0.0025.

| n | $b_1$ emp. | $b_1$ info | $b_2$ emp. | $b_2$ info | $b_3$ (null) emp. | $b_3$ info |
|---|---|---|---|---|---|---|
| 30 | 0.044 | 0.069 | 0.030 | 0.047 | 0.027 | 0.050 |
| 60 | 0.090 | 0.100 | 0.052 | 0.060 | 0.040 | 0.050 |
| 120 | 0.147 | 0.158 | 0.082 | 0.083 | 0.048 | 0.050 |
| 250 | 0.280 | 0.281 | 0.127 | 0.130 | 0.049 | 0.050 |
| 500 | 0.498 | 0.497 | 0.219 | 0.216 | 0.050 | 0.050 |
| 1000 | 0.796 | 0.788 | 0.387 | 0.383 | 0.050 | 0.050 |

From $n = 120$ the mean absolute gap is 0.003. The remaining gaps are real but
small and go both ways (+0.010 for $b_1$ at $n = 120$, -0.008 at $n = 1000$). At
$n = 30$ the formula overstates power by about 0.02 and the null test rejects 2.7%
of the time instead of 5%: the Wald test's small-sample conservativeness.

## ERGMs (`02`, `03`, `04`)

The 30 configurations of the `small` preset (seed 1), 290 (term, $n$) cells.
Empirical power from `03-ergm-empirical.R`, on the per-network conditional
estimator, 30 replicates per cell. Information from `02-ergm-information.R`, 40
setups of 25 simulated networks per configuration. The Monte Carlo standard error
of a cell is up to 0.09, about 40 times the logit run, so the comparison is limited
by noise.

| Term | Cells | Mean abs. gap | Mean signed gap | Within 2 MC SE | Fit SE / info SE |
|---|---|---|---|---|---|
| nodematch | 112 | 0.010 | -0.003 | 100% | 1.01 |
| mutual | 36 | 0.007 | -0.001 | 97% | 0.99 |
| gwesp | 24 | 0.019 | -0.012 | 96% | 1.01 |
| gwdsp | 46 | 0.024 | +0.003 | 98% | 1.06 |
| kstar2 | 36 | 0.027 | -0.002 | 97% | 1.00 |
| kstar3 | 36 | 0.058 | +0.015 | 78% | 1.07 |

Five terms are consistent with the formula within Monte Carlo error, with no
systematic sign, and the fitted standard errors match the information ones within
6%. `kstar3`, with very small effects and unstable fits, is not. Across all cells
the correlation between the two is 0.994.

`data/small_v1_pooled_fit.rds` holds the labels from the earlier estimator, which
held only the total edge count across networks; against the same information power
they correlate 0.914, and the gap was concentrated in `gwdsp` and `kstar2`.

## What is not shown

- Whether the ERGM agreement reaches the logit's 0.01 level. That needs about 1,000
  replicates per cell on a few configurations with intermediate power.
- Small-$n$ behaviour for ERGMs at that precision.
- Network sizes, terms and directed models beyond the `small` design.

## Files

| File | Content |
|---|---|
| `01-logit-power.R` | Logistic-regression experiment (20 s on 5 cores) |
| `02-ergm-information.R` | Information-matrix power for the ERGM configurations |
| `03-ergm-empirical.R` | `small` preset on the per-network estimator (6.4 h on 10 cores) |
| `04-ergm-comparison.R` | The ERGM comparison above |
| `05-null-vs-alternative-information.R` | Logit: information at the truth against null information in the critical value |
| `06-large-effect-null-vs-truth.R` | Same, with a large effect where the two informations differ (ratio 1.36) |
| `07-delta-method-correction.R` | Delta-method correction for the dependence of the SE on the estimate |
| `data/logit_power_10x.rds` | Logit results |
| `data/ergm_information_baseline.rds` | Information-matrix SE and power per cell |
| `data/small_v1_pooled_fit.rds` | Empirical power, earlier estimator |
| `data/small_v2_per_network_fit.rds` | Empirical power, per-network estimator |
| `data/ergm_comparison.rds` | Merged comparison table |
| `data/null_vs_alternative.rds` | Results of `05` |
| `data/large_effect_null_vs_truth.rds` | Results of `06` |
| `data/delta_method_correction.rds` | Results of `07` |
