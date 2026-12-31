# Provenance of copied code

All sources are MIT licensed; the license texts are in `licenses/`.

| File | Source | Commit | Changes |
|---|---|---|---|
| `src/vendor/kind.f90`, `math_const.f90`, `bfgs.f90`, `special.f90`, `garch.f90`, `garch_t.f90`, `csv.f90`, `strings.f90`, `stats.f90`, `linalg.f90`, `gjr.f90`, `nagarch.f90` | [garch-bfgs](https://github.com/beliavsky/garch-bfgs) | `b51badf` | none |
| `src/vendor/sv.f90` | garch-bfgs | `b51badf` | `log(y**2)` replaced by `log(y**2 + sv_offset)`; `sv_offset` is public, 0.001 by default |
| `src/vendor/random.f90` | garch-bfgs | `b51badf` | trimmed to the normal, gamma and t routines |
| `src/vendor/scifort_kinds.f90`, `scifort_random.f90` | [scifort](https://github.com/beliavsky/scifort) `kinds.f90`, `random.f90` | `6b1a747c` | none (renamed) |
| `test/distributions.f90` | garch-bfgs | `b51badf` | none; used only by the tests |
| `test/simulation_smoother.f90` | [fstatsmodels](https://github.com/beliavsky/fstatsmodels) | `3f3df2e` | none; used only by the tests |
| `normal_ppf` in `src/sv_diagnostics.f90` | fstatsmodels `copula.f90` | `3f3df2e` | made elemental; both tails use one branch |

The 10-component mixture constants in `src/sv_mixture.f90` are those of Omori, Chib, Shephard and Nakajima.
They have been checked against Table 1 of the 2004 working paper, and `test_components` checks them against
the exact log chi-square density. The leverage coefficients are computed from the formulas in its section 2.2.

`mix_noncentral` follows equations 9 and 10 of Hiraki, Chib and Omori (2024). Their equation 15 has
`exp(m)` in the drift where the derivation just above it, and their appendix B, have `exp(m/2)`; the code uses the latter.

`src/intraday.f90` and `src/realized_garch.f90` were written for this project. `SPY_rv.csv` was computed by `xrealized` from
one-minute Databento bars; the bars themselves are not included.
