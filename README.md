# optim-vectors

Reference outputs (test vectors) of R's optimisers, for testing clean-room
implementations of SANN, Nelder-Mead / BFGS / CG / L-BFGS-B as `optim` runs
them, Dennis-Schnabel (`nlm`) and PORT (`nlminb`).

**Provenance.** The data are outputs of **R 4.6.2** run as a black box (plain
evaluations of `optim`, `nlm` and `nlminb` in a Linux/amd64 R). **R's sources
(`.R` or `.c`) were not consulted**, and no R closure was printed or deparsed.
The test functions and gradients are written in `driver.R` from the published
definitions (Moré, Garbow & Hillstrom, 1981).

## Contents

| File | Content |
| --- | --- |
| `driver.R` | the R driver that produced the data |
| `data/<method>.json` | one file per method, schema below |
| `vectors_test.go` | parses every JSON, checks the schema and that every decimal equals its hex float |

Regenerate one file with
`Rscript - <method> < driver.R > data/<method>.json`
(`<method>` is one of `neldermead bfgs cg lbfgsb sann nlm nlminb`).

## Problems (standard starts, MGH 1981)

`f(x) = sum r_i(x)^2` (no 1/2); the gradient is `2 J(x)^T r(x)`, analytic.

| name | n | m | start |
| --- | --- | --- | --- |
| `rosenbrock` | 2 | 2 | (-1.2, 1) |
| `beale` | 2 | 3 | (1, 1) |
| `helical_valley` | 3 | 3 | (-1, 0, 0) |
| `wood` | 4 | 6 | (-3, -1, -3, -1) |
| `brown_dennis` | 4 | 20 | (25, 5, -5, -1) |
| `powell_singular` | 4 | 4 | (3, -1, 0, 1) |
| `freudenstein_roth` | 2 | 2 | (0.5, -2) |

## Runs

Seven problems per method, in the order above, ids in the order listed.

| file | ids per problem | runs |
| --- | --- | --- |
| `neldermead.json` | `nelder_mead` | 7 |
| `bfgs.json` | `bfgs_gr`, `bfgs_nogr` | 14 |
| `cg.json` | `cg_type1`, `cg_type2`, `cg_type3` (with gradient) | 21 |
| `lbfgsb.json` | `lbfgsb_gr` | 7 |
| `sann.json` | `sann`: `set.seed(1)`, `maxit=10000`, default candidate generator | 7 |
| `nlm.json` | `nlm_nograd`, `nlm_grad` (gradient attribute) | 14 |
| `nlminb.json` | `nlminb_gr`, `nlminb_nogr` | 14 |

Control settings are R's defaults except `trace` (optim `trace=6`, nlm
`print.level=2`, nlminb `trace=1`), `type` for CG and `maxit=10000` for SANN.
RNG: `RNGkind("Mersenne-Twister","Inversion","Rejection")`. A non-zero
`convergence` is recorded as is (for example maxit reached), not retried.

## Schema (version 1)

Top level: `{"schema":1, "r_version", "rng", "method", "runs":[...]}`.

Every double is a string, twice: `format(x, digits=17)` in the plain field and
`sprintf("%a")` in the `_hex` field (parse with `strconv.ParseFloat`, which
accepts both). Vectors are arrays of strings; `value` is a 1-element array.

Fields of every run:

- `problem`, `id`, `call` (text of the R call, with `f`/`gr` standing for the
  problem), `start`, `start_hex`
- `par`, `par_hex`, `value`, `value_hex`
- `warnings`: array of warning messages (possibly empty)
- `trace`: the lines R printed, captured with `capture.output`

`optim` files (`neldermead bfgs cg lbfgsb sann`) add:
`counts` `{function, gradient}` (gradient is `null` when R reports `NA`),
`convergence` (int), `message` (string or `null`).

`nlm.json` adds: `gradient`, `gradient_hex` (at the estimate), `iterations`,
`code`. Here `value` is `$minimum` and `par` is `$estimate`.

`nlminb.json` adds: `iterations`, `evaluations` `{function, gradient}`,
`convergence`, `message`. Here `value` is `$objective`.

## Licence

BSD-3-Clause, see `LICENSE`.
