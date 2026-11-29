# Driver for optim-vectors. Treats R 4.6.2 as a black box: plain evaluations of
# optim / nlm / nlminb on the Moré-Garbow-Hillstrom (1981) problems below,
# all written here from the published definitions.
#
# Usage: Rscript - <method> < driver.R > <method>.json
# methods: neldermead bfgs cg lbfgsb sann nlm nlminb
#
# Every double is recorded twice: format(x, digits=17) and sprintf("%a").

RNGkind("Mersenne-Twister", "Inversion", "Rejection")

## ---------------------------------------------------------------- problems
# Each problem: residual r(x), Jacobian J(x) (m x n), start x0, name.
# f(x) = sum(r^2) (MGH convention, no 1/2), gradient = 2 t(J) r.
problems <- list(
  list(name = "rosenbrock", x0 = c(-1.2, 1),
       r = function(x) c(10 * (x[2] - x[1]^2), 1 - x[1]),
       J = function(x) rbind(c(-20 * x[1], 10), c(-1, 0))),
  list(name = "beale", x0 = c(1, 1),
       r = function(x) { i <- 1:3; c(1.5, 2.25, 2.625) - x[1] * (1 - x[2]^i) },
       J = function(x) { i <- 1:3
         cbind(-(1 - x[2]^i), x[1] * i * x[2]^(i - 1)) }),
  list(name = "helical_valley", x0 = c(-1, 0, 0),
       r = function(x) {
         th <- atan(x[2] / x[1]) / (2 * pi) + if (x[1] < 0) 0.5 else 0
         c(10 * (x[3] - 10 * th), 10 * (sqrt(x[1]^2 + x[2]^2) - 1), x[3]) },
       J = function(x) {
         rho2 <- x[1]^2 + x[2]^2; rho <- sqrt(rho2)
         rbind(c(100 * x[2] / (2 * pi * rho2), -100 * x[1] / (2 * pi * rho2), 10),
               c(10 * x[1] / rho, 10 * x[2] / rho, 0),
               c(0, 0, 1)) }),
  list(name = "wood", x0 = c(-3, -1, -3, -1),
       r = function(x) c(10 * (x[2] - x[1]^2), 1 - x[1],
                         sqrt(90) * (x[4] - x[3]^2), 1 - x[3],
                         sqrt(10) * (x[2] + x[4] - 2), (x[2] - x[4]) / sqrt(10)),
       J = function(x) rbind(c(-20 * x[1], 10, 0, 0),
                             c(-1, 0, 0, 0),
                             c(0, 0, -2 * sqrt(90) * x[3], sqrt(90)),
                             c(0, 0, -1, 0),
                             c(0, sqrt(10), 0, sqrt(10)),
                             c(0, 1 / sqrt(10), 0, -1 / sqrt(10)))),
  list(name = "brown_dennis", x0 = c(25, 5, -5, -1),
       r = function(x) { t <- (1:20) / 5
         (x[1] + t * x[2] - exp(t))^2 + (x[3] + x[4] * sin(t) - cos(t))^2 },
       J = function(x) { t <- (1:20) / 5
         a <- x[1] + t * x[2] - exp(t); b <- x[3] + x[4] * sin(t) - cos(t)
         cbind(2 * a, 2 * a * t, 2 * b, 2 * b * sin(t)) }),
  list(name = "powell_singular", x0 = c(3, -1, 0, 1),
       r = function(x) c(x[1] + 10 * x[2], sqrt(5) * (x[3] - x[4]),
                         (x[2] - 2 * x[3])^2, sqrt(10) * (x[1] - x[4])^2),
       J = function(x) { u <- x[2] - 2 * x[3]; v <- x[1] - x[4]
         rbind(c(1, 10, 0, 0), c(0, 0, sqrt(5), -sqrt(5)),
               c(0, 2 * u, -4 * u, 0),
               c(2 * sqrt(10) * v, 0, 0, -2 * sqrt(10) * v)) }),
  list(name = "freudenstein_roth", x0 = c(0.5, -2),
       r = function(x) c(-13 + x[1] + ((5 - x[2]) * x[2] - 2) * x[2],
                         -29 + x[1] + ((x[2] + 1) * x[2] - 14) * x[2]),
       J = function(x) rbind(c(1, -3 * x[2]^2 + 10 * x[2] - 2),
                             c(1, 3 * x[2]^2 + 2 * x[2] - 14)))
)

## ------------------------------------------------------------------ JSON
jstr <- function(s) {
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  for (k in c(1:8, 11, 12, 14:31))
    s <- gsub(intToUtf8(k), sprintf("\\u%04x", k), s, fixed = TRUE)
  paste0("\"", s, "\"")
}
jarr <- function(v) paste0("[", paste(v, collapse = ","), "]")
jnum <- function(x) jarr(vapply(x, function(e) jstr(format(e, digits = 17)), ""))
jhex <- function(x) jarr(vapply(x, function(e) jstr(sprintf("%a", e)), ""))
jint <- function(x) if (is.null(x) || length(x) == 0 || is.na(x[1])) "null" else
  if (length(x) == 1) sprintf("%d", as.integer(x)) else jarr(sprintf("%d", as.integer(x)))
jlines <- function(l) jarr(vapply(l, jstr, ""))

## -------------------------------------------------------------- one run
fn <- function(p) function(x) sum(p$r(x)^2)
gr <- function(p) function(x) as.vector(2 * crossprod(p$J(x), p$r(x)))

# Run expr with stdout captured and warnings collected.
capture <- function(expr) {
  warns <- character(0)
  out <- capture.output(res <- withCallingHandlers(expr, warning = function(w) {
    warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }))
  list(res = res, trace = out, warnings = warns)
}

common <- function(p, id, call, extra) {
  paste0("{\"problem\":", jstr(p$name), ",\"id\":", jstr(id),
         ",\"call\":", jstr(call), ",\"start\":", jnum(p$x0),
         ",\"start_hex\":", jhex(p$x0), extra, "}")
}

optim_run <- function(p, id, call, method, usegr, control, seed = NULL) {
  f <- fn(p); g <- if (usegr) gr(p) else NULL
  if (!is.null(seed)) set.seed(seed)
  cp <- capture(optim(p$x0, f, g, method = method, control = control))
  o <- cp$res
  common(p, id, call, paste0(
    ",\"par\":", jnum(o$par), ",\"par_hex\":", jhex(o$par),
    ",\"value\":", jnum(o$value), ",\"value_hex\":", jhex(o$value),
    ",\"counts\":{\"function\":", jint(o$counts[["function"]]),
    ",\"gradient\":", jint(o$counts[["gradient"]]), "}",
    ",\"convergence\":", jint(o$convergence),
    ",\"message\":", if (is.null(o$message)) "null" else jstr(o$message),
    ",\"warnings\":", jlines(cp$warnings),
    ",\"trace\":", jlines(cp$trace)))
}

nlm_run <- function(p, id, call, usegr) {
  f0 <- fn(p); g0 <- gr(p)
  f <- if (usegr) function(x) structure(f0(x), gradient = g0(x)) else f0
  cp <- capture(nlm(f, p$x0, print.level = 2))
  o <- cp$res
  common(p, id, call, paste0(
    ",\"par\":", jnum(o$estimate), ",\"par_hex\":", jhex(o$estimate),
    ",\"value\":", jnum(o$minimum), ",\"value_hex\":", jhex(o$minimum),
    ",\"gradient\":", jnum(o$gradient), ",\"gradient_hex\":", jhex(o$gradient),
    ",\"iterations\":", jint(o$iterations),
    ",\"code\":", jint(o$code),
    ",\"warnings\":", jlines(cp$warnings),
    ",\"trace\":", jlines(cp$trace)))
}

nlminb_run <- function(p, id, call, usegr) {
  f <- fn(p); g <- if (usegr) gr(p) else NULL
  cp <- capture(nlminb(p$x0, f, g, control = list(trace = 1)))
  o <- cp$res
  common(p, id, call, paste0(
    ",\"par\":", jnum(o$par), ",\"par_hex\":", jhex(o$par),
    ",\"value\":", jnum(o$objective), ",\"value_hex\":", jhex(o$objective),
    ",\"iterations\":", jint(o$iterations),
    ",\"evaluations\":{\"function\":", jint(o$evaluations[["function"]]),
    ",\"gradient\":", jint(o$evaluations[["gradient"]]), "}",
    ",\"convergence\":", jint(o$convergence),
    ",\"message\":", jstr(o$message),
    ",\"warnings\":", jlines(cp$warnings),
    ",\"trace\":", jlines(cp$trace)))
}

## ----------------------------------------------------------------- main
method <- commandArgs(trailingOnly = TRUE)[1]
runs <- character(0)
add <- function(x) runs <<- c(runs, x)
tr <- list(trace = 6)
for (p in problems) {
  switch(method,
    neldermead = add(optim_run(p, "nelder_mead", "optim(x0, f, method=\"Nelder-Mead\", control=list(trace=6))",
                               "Nelder-Mead", FALSE, tr)),
    bfgs = {
      add(optim_run(p, "bfgs_gr", "optim(x0, f, gr, method=\"BFGS\", control=list(trace=6))", "BFGS", TRUE, tr))
      add(optim_run(p, "bfgs_nogr", "optim(x0, f, method=\"BFGS\", control=list(trace=6))", "BFGS", FALSE, tr))
    },
    cg = for (ty in 1:3)
      add(optim_run(p, paste0("cg_type", ty),
                    sprintf("optim(x0, f, gr, method=\"CG\", control=list(trace=6, type=%d))", ty),
                    "CG", TRUE, list(trace = 6, type = ty))),
    lbfgsb = add(optim_run(p, "lbfgsb_gr", "optim(x0, f, gr, method=\"L-BFGS-B\", control=list(trace=6))",
                           "L-BFGS-B", TRUE, tr)),
    sann = add(optim_run(p, "sann",
                         "set.seed(1); optim(x0, f, method=\"SANN\", control=list(trace=6, maxit=10000))",
                         "SANN", FALSE, list(trace = 6, maxit = 10000), seed = 1)),
    nlm = {
      add(nlm_run(p, "nlm_nograd", "nlm(f, x0, print.level=2)", FALSE))
      add(nlm_run(p, "nlm_grad", "nlm(f_with_gradient_attribute, x0, print.level=2)", TRUE))
    },
    nlminb = {
      add(nlminb_run(p, "nlminb_gr", "nlminb(x0, f, gr, control=list(trace=1))", TRUE))
      add(nlminb_run(p, "nlminb_nogr", "nlminb(x0, f, control=list(trace=1))", FALSE))
    },
    stop("unknown method ", method))
}
cat("{\"schema\":1,\"r_version\":", jstr(R.version.string),
    ",\"rng\":", jstr(paste(RNGkind(), collapse = ",")),
    ",\"method\":", jstr(method),
    ",\"runs\":", jarr(runs), "}\n", sep = "")
