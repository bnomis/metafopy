# Reference values for the numerical-agreement items of the fourth audit: rma.mv() with struct = "GEN" on konstantopoulos2011 (where nlminb stops on a
# flat ridge), permutest() of a location-scale fit whose permuted scale fits run to the boundary, and the scale standard errors of an identity-link
# location-scale fit at two Richardson depths of numDeriv's Hessian.
#
# Usage (from the repository root):  LC_ALL=C.UTF-8 Rscript src/tests/r/generate_audit4_numerics.R

suppressPackageStartupMessages({
  library(metafor)
  library(metadat)
  library(jsonlite)
})
source("src/tests/r/common.R")
require_pin(c("metafor", "metadat", "jsonlite", "numDeriv"))

num <- function(x) if (is.null(x)) NULL else unname(as.vector(x))
out <- list()

### rma.mv(struct = "GEN"): the likelihood has a flat ridge that continues to rho = -1. Started near the ridge's end R reaches -30.98466 (tau2 =
### 3801.59, 9.6e-4) with year as moderator and -31.86847 without. R's default run stops somewhere on the ridge, which depends on R's version: R 4.3.3
### stopped at -31.47369 with year as moderator; under the pin (R 4.6.2) nlminb does not converge there and rma.mv() stops with an error. A default
### run that errors is recorded as its message, with its log-likelihood and estimates null.
kon <- dat.konstantopoulos2011
fit_or_error <- function(expr) tryCatch(expr, error = function(e) conditionMessage(e))
default_fields <- function(r, prefix) {
  if (is.character(r)) {
    return(setNames(list(NULL, r), paste0(prefix, c("_ll", "_error"))))
  }
  setNames(list(as.numeric(logLik(r)), NULL), paste0(prefix, c("_ll", "_error")))
}
gen_default <- fit_or_error(rma.mv(yi, vi, mods = ~year, random = ~year | district, struct = "GEN", data = kon))
gen_hot <- rma.mv(yi, vi, mods = ~year, random = ~year | district, struct = "GEN", data = kon, control = list(tau2.init = c(3801.59, 9.63e-4), rho.init = -0.9999))
gen_nomods <- fit_or_error(rma.mv(yi, vi, random = ~year | district, struct = "GEN", data = kon))
gen_nomods_hot <- rma.mv(yi, vi, random = ~year | district, struct = "GEN", data = kon, control = list(tau2.init = c(3131.85, 7.94e-4), rho.init = -0.9999))
out$gen <- c(
  list(kon = lapply(kon[c("district", "school", "study", "yi", "vi", "year")], num)),
  default_fields(gen_default, "default"),
  list(
    default_tau2 = if (is.character(gen_default)) NULL else num(gen_default$tau2),
    default_rho = if (is.character(gen_default)) NULL else num(gen_default$rho),
    hot_ll = as.numeric(logLik(gen_hot)), hot_tau2 = num(gen_hot$tau2), hot_rho = num(gen_hot$rho), hot_beta = num(gen_hot$beta),
    nomods_hot_ll = as.numeric(logLik(gen_nomods_hot))
  ),
  default_fields(gen_nomods, "nomods_default")
)

### permutest() of a location-scale fit
bcg <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
res <- rma(yi, vi, mods = ~ablat, scale = ~alloc, data = bcg)
pt <- suppressWarnings(permutest(res, iter = 50, progbar = FALSE, seed = 1))
out$permutest <- list(
  pval = num(pt$pval), QMp = pt$QMp, pval_alpha = num(pt$pval.alpha), QSp = pt$QSp,
  alpha_perm = lapply(pt$alpha.perm, num), zval_alpha_perm = lapply(pt$zval.alpha.perm, num), QS_perm = num(pt$QS.perm)
)

### identity link: the scale coefficient is -3.8e-5, so numDeriv's steps (0.1 * |alpha|, halved) are of rounding-error size at depth r = 8
hes <- function(r) {
  f <- suppressWarnings(rma(yi, vi, scale = ~ablat, link = "identity", data = bcg, control = list(hessianCtrl = list(r = r))))
  list(alpha = num(f$alpha), se_alpha = num(f$se.alpha), ll = as.numeric(logLik(f)))
}
out$identity <- list(r4 = hes(4), r8 = hes(8))

out$meta <- fixture_meta()
write_json(out, "src/tests/reference/phase12/audit4_numerics.json", auto_unbox = TRUE, digits = NA, null = "null", na = "null")
