# fsv: Bayesian stochastic volatility models in Fortran

Implements the estimation algorithms of

- **JPR94**: Jacquier, Polson and Rossi, *Bayesian Analysis of Stochastic Volatility Models*
- **KSC98**: Kim, Shephard and Chib, *Stochastic Volatility: Likelihood Inference and Comparison with ARCH Models*
- **JPR04**: Jacquier, Polson and Rossi, *Bayesian analysis of stochastic volatility models with fat-tails and correlated errors*
- **OCSN**: Omori, Chib, Shephard and Nakajima, *Stochastic volatility with leverage: fast likelihood inference* (2004 working paper)
- **HCO**: Hiraki, Chib and Omori, *Stochastic volatility in mean: efficient analysis by a generalized mixture sampler* (2024)
- **TOW**: Takahashi, Omori and Watanabe, *Estimating stochastic volatility models using daily returns and realized volatility simultaneously* (2007 working paper; 2009)
- **YO**: Yamauchi and Omori, *Dynamic factor, leverage and realized covariances in multivariate stochastic volatility* (2021, [arXiv:2011.06909](https://arxiv.org/abs/2011.06909)); only the factor model for daily returns

```
y_t = exp(x_t/2) sqrt(lambda_t) z_t            returns in percent, demeaned
x_t = mu + phi (x_{t-1} - mu) + sigma v_t      log variance
corr(z_t, v_t) = rho      same-day leverage (JPR04), or
corr(z_t, v_{t+1}) = rho  next-day leverage: today's return, tomorrow's volatility
lambda_t ~ nu/chi2(nu)    optional t errors
```

## Build and run

```
fpm build --profile release
fpm run xsv_fit      --profile release -- SPY.csv SPY.Adjusted 2000 20000 all
fpm run xsv_fit      --profile release -- SPY.csv SPY.Adjusted 1000 20000 nextday
fpm run xsv_vs_garch --profile release -- SPY.csv SPY.Adjusted 1000 99
fpm run xsv_oos      --profile release -- run nagarch_t
fpm run xsv_oos      --profile release -- summary
fpm run xsv_general  --profile release -- SPY.csv SPY.Adjusted 1000
fpm run xsv_in_mean  --profile release -- SPY.csv SPY.Adjusted 1000
fpm run xrealized    --profile release -- minute_bars.csv SPY_rv.csv
fpm run xsv_realized --profile release -- SPY_rv.csv
fpm run xsv_oos      --profile release -- run svrvl_t SPY_rv.csv SPY 300 50
fpm run xfutures     --profile release -- directory_of_15_minute_bars
fpm run xfactor_sv   --profile release -- ES,TY,GC t 6000
fpm run xorder       --profile release
fpm run xcov_oos     --profile release -- 5000
fpm run xsv_simulate --profile release -- 20 1000 10000
fpm test             --profile release
```

Use the release profile: the tests and fits are far slower without optimisation.
The header of each program in `app/` lists its arguments. Nothing is linked externally.

## Samplers

| `method` | Source | Models | Notes |
|---|---|---|---|
| `method_integration` | KSC98 3.3 | basic, next-day leverage | Fastest mixing; the default |
| `method_mixture` | KSC98 3.2 | basic, next-day leverage | |
| `method_single` | KSC98 2.2 | basic, t errors | Exact accept/reject |
| `method_jpr` | JPR94, JPR04 | all | The only one with same-day leverage, or leverage with t errors |

The mixture and integration samplers use an approximation, and return `logw`, the log weights that
correct it. `summarize` and the smoothed volatilities already apply them. Set `mix10 = .true.` for the
10-component mixture of Omori et al. (2007), as the programs do. On 500 simulated returns the weights were
99.6% effective with it, against 61% with KSC's 7 components.

```fortran
call read_returns("SPY.csv", "SPY.Adjusted", 2000, dates, y, ybar)
call rng_init(rng, 1234)
opt%mix10 = .true.
call sv_fit(rng, y, opt, prior_ksc(), res)
call print_summary(res)
```

### Leverage

Set `opt%leverage = .true.`, and `opt%next_day = .true.` for next-day timing. The mixture samplers
handle next-day leverage by the method of Omori et al. (2007): given the mixture indicators, the
return shock is replaced by a linear function of the state. This is a rougher approximation than in the
basic model, and the weights degenerate as the sample grows.
`opt%exact_mh = .true.` (integration sampler only) corrects each sweep with a Metropolis step instead,
so the draws are exact and need no weights. On SPY:

| returns | effective weights | Metropolis acceptance |
|---|---|---|
| 1,000 | 56% | 63% |
| 3,000 | 11% | 37% |
| 7,400 | about 3% at best | 16% |

Use `exact_mh` up to a few thousand returns. Beyond that `method_jpr` mixes about as well.

### Extensions of OCSN

`sv_general` has the models of OCSN section 5, with next-day leverage and their priors: one volatility
component or the sum of two (`nc = 2`), each with its own persistence and leverage, and normal, t (`tail_t`) or
normal log-normal (`tail_ln`) errors. `xsv_general` fits them and compares marginal likelihoods, as in their Table 5.

```fortran
call gsv_fit(rng, gsv_model(nc=2, tail=tail_t), y, gsv_options(), gsv_prior(), res)
```

- By default each sweep has the Metropolis correction described above. `exact_mh = .false.` gives the paper's
  weights, which collapse when draws of `rho` come near -1: the log weights then fall by hundreds.
- On long samples that correction, applied to all days at once, can reject for thousands of sweeps. Two more
  exact steps follow it: states redrawn in blocks of about 100 days, and parameters updated given the states.
  Two components with t errors still mix slowly; compare runs from different seeds.
- Marginal likelihoods use importance sampling with the particle filter's unbiased likelihood, not the
  method of Chib (1995), and come with a standard error.
- Parameters are proposed from an adapted t distribution or random walk instead of a Laplace approximation.

Log marginal likelihoods of `xsv_general` for SPY to June 2022, relative to leverage alone (simulation s.e. 0.04 to 0.10):

| model | last 1,000 returns | last 3,000 returns |
|---|---|---|
| no leverage | -28.3 | -90.7 |
| leverage | 0 | 0 |
| leverage, t errors | +0.9 | +6.5 |
| leverage, log-normal errors | -1.0 | +4.7 |
| two components | +0.4 | +2.7 |
| two components, t errors | +0.8 | +6.9 |
| two components, log-normal errors | -1.0 | +4.9 |

### Volatility in mean

HCO let the mean of returns depend on volatility, `y_t = b*exp(h_t/2) + exp(h_t/2)*z_t`, so that `b` is a risk
premium per unit of volatility. Use `gsv_model(mean=mean_vol)` for it and `mean_const` for a constant mean, with
returns that have not been demeaned. `xsv_in_mean` compares zero, constant and volatility-dependent means.

- The 30-component mixture for the log of a noncentral chi-square, which depends on `b`, is `mix_noncentral`.
- As in the paper, volatility in mean is for normal errors. It can be combined with two components, which the
  paper does not do. A constant mean can be combined with any errors.
- The correction for the mixture is the paper's Algorithm 2 and 3 step, followed by the block and centred steps above.
- Not translated: the paper's SVM II and III (mean in `exp(h_t)` or `h_t`), for which it gives no sampler, its
  GARCH-in-mean and EGARCH-in-mean comparisons, and its bond data.

Log marginal likelihoods of `xsv_in_mean` for SPY to June 2022, relative to leverage with a constant mean (simulation
s.e. 0.04 to 0.11). A constant mean is preferred to one that rises with volatility:

| | mean | last 1,000 returns | last 3,000 returns |
|---|---|---|---|
| no leverage | zero | -33.5 | -113.0 |
| no leverage | constant | -22.3 | -80.7 |
| no leverage | in volatility (SVM) | -30.2 | -96.4 |
| leverage | zero | -2.1 | -6.8 |
| leverage | constant | 0 | 0 |
| leverage | in volatility (SVML) | -2.5 | -2.6 |
| two components | constant | +0.3 | +2.8 |
| two components | in volatility | -2.3 | -0.1 |

On all 7,400 returns, the constant mean with leverage is 0.048% a day (90% interval 0.034 to 0.061), and `b` with
leverage is 0.052 (0.033 to 0.072). Without leverage both are about 0.087.

### Realized variance

TOW observe a daily realized variance from intraday prices along with the return:

```
log(RV_t) = xi + h_t + u_t,   u_t ~ N(0, su**2)
```

`xi` is the net bias: negative because RV omits the overnight return, positive from microstructure noise. Use
`gsv_model(rv=rv_bias)`, or `rv_plain` for `xi = 0`, and pass `log(RV)` as the argument `x` of `gsv_fit`, `gsv_filter` and
`gsv_marglik`. It can be combined with leverage, heavy tails and two components, which the paper does not do.

- The equation is linear in the state, so it is one more observation for the Kalman filter. The paper samples
  the states by the method of Shephard and Pitt instead.
- The paper does not give its priors. Here `xi ~ N(0,1)` and `su**2 ~ IG(2.5, 0.15)`; the others are those of OCSN.
- `xrealized` makes the daily file from one-minute bars with UTC times. `SPY_rv.csv` covers 28 March 2023 to
  2 June 2026. Its prices are not adjusted for dividends.

Results for SPY, 797 returns (`xsv_realized`, posterior means):

| | phi | sigma | rho | xi | su | log marginal likelihood |
|---|---|---|---|---|---|---|
| RV1, no bias | 0.855 | 0.391 | | | 0.348 | -1632.2 |
| RV1, bias (SV-RVC) | 0.852 | 0.395 | | -0.490 | 0.335 | -1585.9 |
| RV1, bias, leverage | 0.872 | 0.327 | -0.449 | -0.489 | 0.397 | **-1561.3** |
| RV1, bias, leverage, t | 0.874 | 0.323 | -0.462 | -0.401 | 0.399 | -1561.5 |
| RV5, bias, leverage | 0.854 | 0.357 | -0.473 | -0.546 | 0.453 | -1648.4 |

The marginal likelihoods are for returns and RV together. They can be compared only between models of the same
RV series, so not between RV1 and RV5, nor with models of the returns alone.

### Factor model for several series

`factor_sv` has `y_t = B*f_t + e_t`, where each factor and each `e_i` is a univariate stochastic volatility process of
`sv_general`, the factors with next-day leverage. `xfutures` makes daily returns and realized covariances (9:30 to 16:00 New York
time) from 15-minute bars of individual futures contracts, without false returns at the rolls. `xfactor_sv` fits the model to them.

- **Loadings** are free except for a 1 on one anchor series per factor. YO use a lower triangular `B`, with which the
  covariance of the first two series could never change sign.
- **Not implemented:** the factors' mean and autoregression, and YO's realized factor and realized covariances.

Correlation of ES and TY, September 2009 to December 2024, seven futures (ES, TY, GC, CL, HG, EU, JY), t errors:

| year | 2 factors | 3 factors | 4 factors | returns |
|---|---|---|---|---|
| 2011 | -0.38 | -0.40 | -0.59 | -0.65 |
| 2022 | -0.17 | -0.05 | -0.11 | 0.21 |
| 2024 | -0.21 | -0.11 | -0.08 | 0.04 |

Three factors follow the direction of the change but not all of it, and a fourth adds little. With three or four factors some
parameters have only about 10 effective draws out of 6,000. Smoothed correlations from two seeds differ by less than 0.01 on average.

## Out-of-sample comparison

`xsv_oos run <model>` writes one-day density, value-at-risk and 1, 5 and 20-day variance forecasts to
`oos_<model>.csv`; `xsv_oos summary` compares the models that have been run. Models: `garch`, `gjr`,
`nagarch`, `sv`, `svsame`, `svnext`, each also with `_t` for t errors, and `garch_st` and `nagarch_st` with skewed t errors.
Also `svnext_ln`, `svsp` and `svsp_t` from `sv_general` (log-normal errors; two components), and, for files with realized
variances, `svrv` (SV-RVC), `svrvl` and `svrvl_t` (with next-day leverage, and t errors) and the realized GARCH of Hansen, Huang
and Shek (2012), `rgarch`, `rgarch_t` and `rgarch_st`. They can run at the same time in separate processes.
Parameters are re-estimated every 250 days on all earlier data, and the mean removed is that of the earlier data.

Results for SPY, 5,400 forecasts from January 2001 to June 2022, first 2,000 returns for training:

| model | log score vs `nagarch_t` (t-stat) | QLIKE, 1 day | 1% VaR hits | 5% VaR hits |
|---|---|---|---|---|
| `garch` | -278.6 (-8.1) | 0.399 | 2.04% | 5.85% |
| `garch_t` | -152.1 (-9.8) | 0.404 | 1.54% | 6.39% |
| `garch_st` | -117.9 (-7.1) | 0.403 | 1.26% | 5.81% |
| `gjr` | -177.7 (-5.3) | 0.368 | 1.94% | 5.57% |
| `gjr_t` | -48.2 (-5.7) | 0.369 | 1.35% | 6.00% |
| `nagarch` | -112.3 (-3.8) | 0.359 | 1.98% | 5.89% |
| `nagarch_t` | 0 | 0.360 | 1.50% | 6.28% |
| **`nagarch_st`** | **+43.0 (7.4)** | 0.360 | 1.24% | 5.72% |
| `sv` | -161.4 (-9.4) | 0.399 | 1.81% | 6.11% |
| `sv_t` | -160.0 (-9.2) | 0.414 | 1.59% | 6.24% |
| `svsame` | +6.7 (0.5) | 0.368 | 1.15% | 4.87% |
| `svsame_t` | +7.1 (0.6) | 0.374 | 0.94% | 4.63% |
| `svnext` | -26.5 (-2.8) | 0.365 | 1.91% | 6.33% |
| `svnext_t` | -14.3 (-1.7) | 0.370 | 1.59% | 6.37% |
| `svnext_ln` | -16.8 (-2.0) | 0.371 | 1.52% | 6.41% |
| `svsp` | -17.2 (-1.6) | 0.369 | 1.67% | 6.39% |
| `svsp_t` | +7.9 (0.6) | 0.355 | 1.80% | 6.35% |

The variance proxy is the squared overnight return plus the Garman-Klass estimate for the trading day.
Lower QLIKE is better. `nagarch_st` has the best density forecasts: it beats the best SV model, `svsp_t`, by 35 log
points (t = 2.4), and is the only model to pass the Kolmogorov-Smirnov test of its forecast probabilities
(narrowly). Only the same-day SV models pass the coverage test at both value-at-risk levels. SV forecasts use posterior means of
the parameters, not the full posterior.

### With realized variances

SPY, 497 forecasts from June 2024 to June 2026 with parameters re-estimated every 50 days. The first fit has only 300
returns, and few differences are significant. The variance proxy here is the squared overnight return plus RV1, which
favours models that use RV1, so QLIKE against the squared daily return is also shown.

| model | log score vs `nagarch_st` (t-stat) | QLIKE, 1 day | 1 day, y**2 | 5 days | 20 days | 1% VaR hits | 5% VaR hits |
|---|---|---|---|---|---|---|---|
| `nagarch_st` | 0 | 0.447 | 0.682 | 0.343 | **0.303** | 2.41% | 6.64% |
| `gjr_t` | -6.5 (-0.9) | 0.361 | 0.688 | **0.280** | 0.323 | 2.41% | 7.65% |
| `svnext` | -16.8 (-2.1) | 0.437 | 0.731 | 0.385 | 0.428 | 3.02% | 7.44% |
| `svnext_t` | -18.9 (-1.8) | 0.497 | 0.777 | 0.428 | 0.448 | 3.22% | 7.44% |
| `svrv` | +1.4 (0.2) | 0.339 | 0.657 | 0.314 | 0.427 | 2.21% | 7.44% |
| `svrvl` | +1.6 (0.2) | 0.326 | **0.637** | 0.304 | 0.412 | 2.62% | 7.44% |
| `svrvl_t` | +7.2 (0.9) | **0.326** | **0.637** | 0.304 | 0.409 | 2.01% | 7.44% |
| `rgarch` | -27.8 (-1.6) | 0.383 | 0.703 | 0.373 | 0.474 | 2.21% | 7.04% |
| `rgarch_t` | +3.8 (0.6) | 0.356 | 0.673 | 0.336 | 0.437 | 2.21% | 7.24% |
| `rgarch_st` | **+9.2 (1.5)** | 0.353 | 0.670 | 0.332 | 0.434 | 1.81% | 6.24% |

### Covariance matrices

`xcov_oos` compares day-ahead forecasts of the covariance matrix of the seven futures: 1,730 test days from 2018 to 2024,
with constants tuned on the days before. Differences are from `filter`, with t-statistics in parentheses. The portfolio has
minimum forecast variance, with each series first scaled to equal risk.

| model | log score | QLIKE per day | portfolio sd, % a year |
|---|---|---|---|
| **`realized`**: weighted average of realized covariances, scaled to the returns | **+289.6 (6.6)** | **-0.218 (-2.9)** | **8.06 (-2.3)** |
| `dcc`: GJR variances with t errors, dynamic conditional correlations | +139.3 (3.4) | -0.068 (-0.9) | 8.35 (-0.9) |
| `filter-av`: `filter` averaged over 200 random orders | +57.9 (3.4) | -0.085 (-3.1) | 8.33 (-2.9) |
| `filter`: Cholesky regressions with drifting coefficients and variances | 0 | 0 | 8.46 |
| `factor`: three-factor SV, t errors, refitted four times | -107.1 (-1.2) | +0.246 (1.3) | 8.48 (0.1) |
| `rolling`: last 90 days | -308.5 (-5.1) | +1.052 (3.5) | 8.45 (-0.1) |
| `static`: all earlier days | -871.0 (-9.6) | +2.694 (4.3) | 9.59 (5.0) |

The factor model has fixed loadings and misses the change in sign of the stock-bond correlation: it forecasts -0.15 on average
from July 2023, against 0.16 in the returns and 0.14 from `realized`. Its forecasts use posterior means of the parameters.

`xorder` scores all 5,040 orders of the series in `filter`. Drifting coefficients add 274 to the log score of the test days
(t = 7.0). The order matters much less: the best one in training did not beat ES, TY, GC, CL, EU, JY, HG.

## Differences from the papers

1. **JPR04 `lambda` and `nu` draws** (eqs. 6-7) ignore `rho`. Here `lambda` is drawn exactly from its
   conditional, and `nu` by Metropolis with `lambda` integrated out.
2. **JPR04 eq. 13** is replaced by the exact conjugate posterior, and the `phi` and `(psi, Omega)`
   draws account for the initial state.
   `literal_jpr04 = .true.` restores the printed equations. They fail the Geweke test, and they matter:

   | 20 series, T = 1000 | true | corrected, average | printed, average |
   |---|---|---|---|
   | phi | 0.95 | 0.936 | 0.923 |
   | sigma | 0.26 | 0.278 | 0.320 |
   | rho | -0.60 | -0.593 | -0.453 |
   | nu | 10 | 16.0 | 19.6 |

   JPR04 Table 1 reports an average `rho` of -0.42 for this design.
3. **KSC98 accept/reject steps** expand at a better point (`tangent_point`). With the paper's choice the
   acceptance rate is almost zero after a large return and the program stalls. The draws remain exact.
4. **KSC98 likelihood**: `grid_loglik` integrates numerically and has no simulation noise. It is used for
   model comparison. The particle filter is also provided.
5. **KSC98 integration sampler**: the proposal is tuned during burn-in and then frozen, instead of
   the paper's separate pilot run.
6. **GARCH prior**: KSC98 do not specify the diffuse prior on the unconditional variance. Its log is N(0,10) here.

## Cautions

- **Level under same-day leverage.** JPR04 correlate `z_t` with the shock to `x_t` itself, which implies
  a negative mean return when `rho < 0`. That conflicts with demeaned data, and `mu` absorbs the conflict: on the
  last 1,000 SPY returns, a shift of -0.10% a day moved `mu` from 0.90 to -0.08. `phi`, `sigma` and `rho`
  barely moved. Do not rely on `mu`, `beta` or long-horizon volatility forecasts from the same-day models.
- **Level under next-day leverage.** The model implies a zero mean return, so demeaned data are consistent with it,
  but `mu` is still sensitive to an error in the mean: the same shift moved it from -0.06 to -0.70.
  The standard error of the mean of those returns is about 0.04% a day.
- **Bayes factors for leverage.** The JPR04 (Savage-Dickey) estimate is accurate when leverage is weak, but
  meaningless when `rho = 0` is far from every draw, as for SPY. Use the marginal likelihoods.
- `rho` from `sv.f90` (quasi-ML) refers to next-day timing. Do not compare it with the same-day models.
- `garch_fit_ml` and `sv.f90` keep data in module variables and are not thread-safe. `sv_fit` is.

## Tests

- `test_components`: random draws, mixture constants, `lambda` conditional, state smoother against fstatsmodels,
  collapsed likelihood, grid likelihood against the particle filter
- `test_geweke`: joint-distribution test of the exact samplers in ten configurations
- `test_leverage`: next-day leverage, all samplers against each other, with marginal likelihoods
- `test_posteriors`: all samplers against a numerically integrated posterior
- `test_general`: the OCSN, HCO and TOW models: joint-distribution tests of 14 models, filter, forecasts, marginal likelihood.
  Any argument runs only the tests with realized variances
- `test_realized`: the reader of one-minute bars, and realized GARCH against simulation
- `test_factor`: joint-distribution tests of the factor model, recovery of known loadings, its particle filter, the
  Cholesky filter, and the reader of futures contracts
- `test_forecast`: GARCH family fits and forecasts, and SV forecasts, against simulation
- `test_bayes_factors`: JPR04 Bayes factors against marginal likelihoods

The published estimates have not been reproduced, because the papers' data sets are not available here.

See `PROVENANCE.md` for copied code and `PLAN.md` for the original plan.
