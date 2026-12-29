# Plan: Bayesian stochastic volatility estimation in Fortran

> **Status, 2026-12-28.** Phases 1-7 are implemented; see `README.md`. Decisions taken: modules are copied,
> the faster samplers came first, and next-day leverage timing was added in a second round, with the mixture samplers
> extended to it. An out-of-sample comparison with GARCH models was added third. Not done: reproducing the
> published estimates (no data), and updating `SPY.csv`.

## 1. Papers and what each contributes

| Tag | Paper | Algorithms to implement |
|---|---|---|
| JPR94 | Jacquier, Polson, Rossi, *Bayesian Analysis of Stochastic Volatility Models* (JBES; the PDF is the 2002 reprint) | Cyclic accept/reject-Metropolis sampler with an inverse-gamma blanket; smoothing; multi-step forecasting |
| KSC98 | Kim, Shephard, Chib, *Stochastic Volatility: Likelihood Inference and Comparison with ARCH Models* | Single-move Gibbs; 7-component offset-mixture sampler; integration sampler; reweighting to the exact posterior; particle filter, diagnostics and likelihood; non-nested LR tests and Bayes factors against GARCH and t-GARCH |
| JPR04 | Jacquier, Polson, Rossi, *...with fat-tails and correlated errors* (J. Econometrics) | Student-t errors, leverage, both together; Bayes factors among the four models |

Not planned: the KSC98 section 6 sketches (richer dynamics, missing data,
semi-parametric errors, multivariate factor SV). The one exception is heavy
tails, which JPR04 covers.

## 2. Model conventions

Use one internal form: `x_t = log variance`, `x_t = mu + phi*(x_{t-1} - mu) + sigma*v_t`,
`y_t = exp(x_t/2) * sqrt(lambda_t) * z_t`. Convert at the edges, because the papers differ:

- **Intercept.** JPR use `alpha = mu*(1 - phi)`; KSC use `mu` and report `beta = exp(mu/2)`.
- **Meaning of `h`.** It is the variance in JPR and the log variance in KSC.
- **Student-t scale.** JPR04 errors are an ordinary t with variance `nu/(nu-2)`. KSC
  section 6.3 and `sv.f90` in garch-bfgs use a unit-variance t. `mu` is not comparable
  between them without adding `log(nu/(nu-2))` to the JPR04 value.
- **Leverage timing.** JPR04 correlates the return at `t` with the volatility shock that
  produces `h_t`. `sv.f90` correlates it with the shock that produces `h_{t+1}`.
  These are different models, so their `rho` estimates should not be expected to agree.
- **Units.** Returns are in percent and demeaned, as in KSC eq. 8. The offset `c = 0.001`
  assumes this: with decimal returns it would be larger than SPY's daily variance (about 0.00014).

Priors are a derived type with `ksc` and `jpr` presets, so any sampler can run under either.

- KSC: `sigma^2 ~ IG(5/2, 0.05/2)`; `(phi+1)/2 ~ Beta(20, 1.5)`; diffuse `mu`, or `N(0,10)` for Bayes factors.
- JPR04: `alpha ~ N(0,100)`; `delta ~ N(0,10)` truncated to stationarity; `sigma` inverse gamma
  with 1 degree of freedom and sum of squares 0.005; `nu` uniform on the integers 3..40;
  `psi | Omega ~ N(0, Omega/2)`.

## 3. Places where JPR04 should not be transcribed literally

I checked the first two numerically.

1. **Drawing `lambda_t` and `nu` when `rho /= 0`.** Section 2.4 reuses eqs. 6-7, but those
   ignore that `z_t | v_t ~ N(rho*v_t, 1 - rho^2)`. With `rho = -0.5`, `nu = 10`,
   `y_t/sqrt(h_t) = -2.5`, `v_t = -2`, the exact conditional mean of `lambda_t` is 2.62;
   eq. 6 gives 1.81. They agree at `rho = 0`.
   *Fix:* draw `lambda_t` by Metropolis-Hastings with eq. 6 as the proposal, and draw `nu`
   from its discrete conditional given `lambda`. If `nu` mixes slowly, integrate `lambda_t`
   out by one-dimensional quadrature.
2. **Eq. 13, `Omega` draw.** It uses `nu0 + T - 1` degrees of freedom and omits the prior's
   shrinkage term. With the stated `N(0, Omega/p0)` prior, conjugacy gives `nu0 + T` and an extra
   `p0*a11/(p0 + a11)*psi_hat^2`. In a T = 20 example the exact mean was 0.325 against
   0.343 from eq. 13. The gap is negligible for SPY but would fail a strict sampler test.
3. **The regression draw of `(alpha, delta)`.** As I read it, it ignores the information in
   the initial state `h_0`, which is drawn from the stationary process. Add a
   Metropolis-Hastings correction, as KSC do for `phi`.

Use the corrected versions by default, with a `literal_jpr04` switch to measure the difference.
Derive eq. 22 (Savage-Dickey) afresh from the corrected conditional.

## 4. Reuse

Versions inspected: garch-bfgs `b51badf`, scifort `6b1a747c`, fstatsmodels `3f3df2e`.

| Need | Source | How |
|---|---|---|
| Quasi-ML fit (KSC section 2.1; starting values) | garch-bfgs `sv.f90`, `bfgs.f90`, `special.f90` | Copy; add the offset to `log(y**2)`, which is `-Infinity` for a zero return |
| GARCH, t-GARCH likelihoods and simulation | garch-bfgs `garch.f90`, `garch_t.f90` | Copy; `garch_obj` already starts at the unconditional variance, as KSC specify. Check `garch_t_obj` |
| Price input, summary statistics, ACF, Cholesky | garch-bfgs `csv.f90`, `strings.f90`, `stats.f90`, `linalg.f90` | Copy |
| Normal and gamma draws | garch-bfgs `random.f90` | Take only these routines, and pass in a generator state |
| Reproducible generator, one state per chain | scifort `random.f90` (155 lines) | Copy |
| Normal, chi-square and t distribution functions | scifort | Copy the few modules needed |
| Ljung-Box, Jarque-Bera | fstatsmodels `tsa.f90`, `diagnostic.f90` | Copy those routines |
| Simulation smoother | fstatsmodels `simulation_smoother.f90` | **Test oracle only.** It handles general matrices, validates inputs and allocates on each call; the sampler needs a scalar version called tens of thousands of times |
| Kalman smoother cross-check | AutoregressiveStochasticVolatility `arsv_smooth.f90` | Test only |
| Plots | Gnuplot-Fortran | Optional |

`fstochvolmodels` is mainly option pricing and calibration, so I expect little reuse from it.

**Recommendation: copy the small set of modules instead of depending on whole packages.**
scifort alone pulls in four git dependencies. Record the source repo, commit and license of each
copied file in `PROVENANCE.md`; check the license of the Gnuplot-Fortran repo first, as none is declared.

`garch_mod`, `garch_t_mod` and `sv_mod` hold data in saved module variables, so they are not
thread-safe. Parallelise over MCMC chains, not over GARCH fits, unless that is changed.

## 5. Layout (fpm package, gfortran 16.2)

```
fpm.toml   PROVENANCE.md   README.md
src/vendor/            copied modules
src/sv_types.f90       parameters, priors, options, results
src/sv_rng.f90         generator state; normal, gamma, inverse gamma, beta, categorical
src/sv_simulate.f90    all four models
src/sv_params.f90      draws of mu, phi, sigma; (psi, Omega); lambda, nu
src/sv_single.f90      KSC single-move and JPR accept/reject-Metropolis volatility draws
src/sv_mixture.f90     KSC Table 4, scalar filter, simulation smoother, indicator draws
src/sv_integration.f90 augmented filter and integration sampler
src/sv_reweight.f90    importance weights, effective sample size, resampling
src/sv_particle.f90    filter, likelihood, forecast uniforms
src/sv_bayes_factor.f90
src/sv_diagnostics.f90 Parzen inefficiency factors, Monte Carlo errors, summaries
app/xsv_spy.f90   app/xsv_simulate.f90   app/xsv_vs_garch.f90
test/
```

Store parameter draws in full, but only running means and selected quantiles of the volatilities:
7,400 days by 50,000 draws would take about 3 GB.

## 6. Phases

Each phase ends with passing tests.

1. **Foundation.** Package, copied modules, data input, simulator, generator, diagnostics.
   *Done when:* random draws match known moments and quasi-ML recovers simulated parameters.
2. **Basic model, single-move.** KSC accept/reject (eqs. 3-7) and JPR94 inverse-gamma sampler.
   *Done when:* both give the same posterior under the same prior, and JPR94 accepts
   70-80% of draws and repeats fewer than 5%, as the paper reports.
3. **Mixture sampler.** Scalar filter and simulation smoother, then reweighting.
   *Done when:* the smoother matches the fstatsmodels mean and variance, and reweighted results match phase 2.
4. **Integration sampler.** `(phi, sigma^2)` with `mu` and the volatilities integrated out.
   Replace KSC's Gilks-Best-Tan pilot run with an optimizer-based or adaptive pilot proposal.
   *Done when:* it matches phase 3 with much lower inefficiency factors.
5. **Filter and model comparison.** Particle filter, likelihood, forecast diagnostics,
   LR tests against GARCH and t-GARCH, marginal likelihoods.
   *Done when:* the likelihood agrees with a grid-based numerical filter on a short series.
6. **JPR04.** Fat tails, then leverage, then both, then Bayes factors.
   *Done when:* each extension reduces to the simpler model at its limit and passes the Geweke test below.
7. **SPY application and documentation.**

Phases 1-4 already give a useful estimator. Phase 6 depends only on phases 1-2, so it can
come before phases 3-5 if leverage matters more to you than speed.

## 7. Verification

- **Geweke joint-distribution test** for every sampler: draws from the prior must match draws from
  alternating the sampler with data simulation. This is what catches errors like those in section 3.
- **Independent samplers, same posterior:** single-move, JPR94, mixture and integration
  agree within Monte Carlo error.
- **Mixture constants:** Table 4 as read from the scan has weights summing to 1, mean 0.0000 and
  variance 4.93485 (target pi^2/2 = 4.93480). Keep this as a unit test.
- **Published results, if the data can be found.** Sterling/dollar, 1 Oct 1981 to 28 Jun 1985, n = 946:
  posterior means `phi` 0.978, `sigma` 0.158, `beta` 0.649; log-likelihoods of -928.13 for GARCH and
  -917.22 for t-GARCH; LR statistics of 19.14 and -2.68. The series is not in this directory.
- **Published simulations:** JPR04 Table 1 design (`phi` 0.95, `sigma` 0.26, `nu` 10, `rho` -0.6,
  T = 1000), with fewer than its 500 replications at first.

## 8. SPY data

`SPY.csv` has 7,401 daily prices from 1993-01-29 to 2022-06-17, sorted and without duplicate
dates. The largest gap is 7 calendar days, and 60 adjusted returns are zero.

- Updating is worthwhile but not needed until phase 7. Keep the current file fixed for
  development so test results do not move.
- **Replace the whole file rather than appending.** Adjusted closes are rescaled after every dividend,
  so appended rows would create a false return at the join.
- Keep the same column names; the programs will use `SPY.Adjusted`.
- Start with the most recent 1,000-2,000 returns, then run the full sample.

## 9. Risks

- **Reweighting may degrade on the full sample.** The log weight sums one error per day, and SPY
  has about eight times as many days as KSC's series. Report the effective sample size every time. If
  it collapses, use a Metropolis-Hastings correction or a finer mixture.
- **Single-move samplers mix slowly.** KSC report inefficiency factors up to about 390 for
  `sigma` in the sterling series. Never report a posterior without these factors.
- **The fat-tail Bayes factor (eq. 21) averages likelihood ratios** and may be dominated by a few
  draws. Compute it on the log scale, report a batch standard error, and cross-check it with
  particle-filter marginal likelihoods.
- **The LR test is the most expensive step:** 99 simulated series, each needing a full MCMC fit. Make the count an option.

## 10. Decisions for you

1. **Copy modules or depend on the packages?** Recommended: copy.
2. **Phase order:** speed first (as listed) or leverage and fat tails first?
3. **Add next-day leverage timing** (as in `sv.f90`) as an option beside JPR04's? It is outside these
   papers, but would allow a direct comparison with your existing fits. Recommended: yes, after phase 6.
