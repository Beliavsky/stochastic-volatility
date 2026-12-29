# fsv: Bayesian stochastic volatility models in Fortran

Implements the estimation algorithms of

- **JPR94**: Jacquier, Polson and Rossi, *Bayesian Analysis of Stochastic Volatility Models*
- **KSC98**: Kim, Shephard and Chib, *Stochastic Volatility: Likelihood Inference and Comparison with ARCH Models*
- **JPR04**: Jacquier, Polson and Rossi, *Bayesian analysis of stochastic volatility models with fat-tails and correlated errors*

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

## Out-of-sample comparison

`xsv_oos run <model>` writes one-day density, value-at-risk and 1, 5 and 20-day variance forecasts to
`oos_<model>.csv`; `xsv_oos summary` compares the models that have been run. Models: `garch`, `gjr`,
`nagarch`, `sv`, `svsame`, `svnext`, each also with `_t` for t errors, and `garch_st` and `nagarch_st` with skewed t errors. They can run at the same time in separate processes.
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

The variance proxy is the squared overnight return plus the Garman-Klass estimate for the trading day.
Lower QLIKE is better. `nagarch_st` has the best density forecasts: it beats the best SV model by 36 log
points (t = 3.2), and is the only model to pass the Kolmogorov-Smirnov test of its forecast probabilities
(narrowly). Only the same-day SV models pass the coverage test at both value-at-risk levels. SV forecasts use posterior means of
the parameters, not the full posterior.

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
- `test_forecast`: GARCH family fits and forecasts, and SV forecasts, against simulation
- `test_bayes_factors`: JPR04 Bayes factors against marginal likelihoods

The published estimates have not been reproduced, because the papers' data sets are not available here.

See `PROVENANCE.md` for copied code and `PLAN.md` for the original plan.
