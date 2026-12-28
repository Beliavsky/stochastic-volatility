# fsv: Bayesian stochastic volatility models in Fortran

Implements the estimation algorithms of

- **JPR94**: Jacquier, Polson and Rossi, *Bayesian Analysis of Stochastic Volatility Models*
- **KSC98**: Kim, Shephard and Chib, *Stochastic Volatility: Likelihood Inference and Comparison with ARCH Models*
- **JPR04**: Jacquier, Polson and Rossi, *Bayesian analysis of stochastic volatility models with fat-tails and correlated errors*

```
y_t = exp(x_t/2) sqrt(lambda_t) z_t            returns in percent, demeaned
x_t = mu + phi (x_{t-1} - mu) + sigma v_t      log variance
corr(z_t, v_t) = rho,  lambda_t ~ nu/chi2(nu)  optional leverage and t errors
```

## Build and run

```
fpm build --profile release
fpm run xsv_fit      --profile release -- SPY.csv SPY.Adjusted 2000 20000 all
fpm run xsv_vs_garch --profile release -- SPY.csv SPY.Adjusted 1000 99
fpm run xsv_simulate --profile release -- 20 1000 10000
fpm test             --profile release
```

Use the release profile: the tests and fits are far slower without optimisation.
The header of each program in `app/` lists its arguments. Nothing is linked externally.

## Samplers

| `method` | Source | Models | Notes |
|---|---|---|---|
| `method_integration` | KSC98 3.3 | basic | Fastest mixing; the default |
| `method_mixture` | KSC98 3.2 | basic | |
| `method_single` | KSC98 2.2 | basic, t errors | Exact accept/reject |
| `method_jpr` | JPR94, JPR04 | all four | The only one with leverage |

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
  barely moved. Do not rely on `mu`, `beta` or long-horizon volatility forecasts from the leverage models.
  Next-day timing avoids this and is not implemented yet.
- **Bayes factors for leverage.** The JPR04 (Savage-Dickey) estimate is accurate when leverage is weak, but
  meaningless when `rho = 0` is far from every draw, as for SPY. Use the marginal likelihoods.
- `rho` from `sv.f90` (quasi-ML) refers to next-day timing and is not comparable.
- `garch_fit_ml` and `sv.f90` keep data in module variables and are not thread-safe. `sv_fit` is.

## Tests

- `test_components`: random draws, mixture constants, `lambda` conditional, state smoother against fstatsmodels,
  collapsed likelihood, grid likelihood against the particle filter
- `test_geweke`: joint-distribution test of the exact samplers in six configurations
- `test_posteriors`: all samplers against a numerically integrated posterior
- `test_bayes_factors`: JPR04 Bayes factors against marginal likelihoods

The published estimates have not been reproduced, because the papers' data sets are not available here.

See `PROVENANCE.md` for copied code and `PLAN.md` for the original plan.
