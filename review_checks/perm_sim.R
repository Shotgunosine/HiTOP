# Review check: Type I error of the pipeline's permutation tests (unscaled DWLS chisq /
# delta-chisq under group-label permutation, Wu-Estabrook ladder, theta, std.lv) when
# STRICT invariance holds exactly but the groups differ in latent mean/variance.
# Compared with the scaled (WLSMV) parametric tests on the same data.
suppressMessages({library(lavaan); library(semTools); library(parallel)})
a <- commandArgs(trailingOnly = TRUE)
cond <- a[1]; nrep <- as.integer(a[2]); nperm <- as.integer(a[3]); cores <- as.integer(a[4]); out <- a[5]
items <- paste0("y", 1:5)
lam <- c(0.7, 1.4, 0.9, 0.9, 1.0)
C <- list(
  control = list(n = c(497, 305), tau = c(0.15, 0.9, 1.6), mu = 0,    psi = 1),    # exchangeable groups
  gp_en   = list(n = c(497, 305), tau = c(0.15, 0.9, 1.6), mu = 1.0,  psi = 0.5),  # floor-heavy ref, focal +1 SD
  val_gp  = list(n = c(496, 497), tau = c(-0.7, 0.0, 0.7), mu = -1.2, psi = 1.9)   # flat ref, focal -1.2 SD
)[[cond]]
gen1 <- function(n, mu, psi, lab) {
  eta <- rnorm(n, mu, sqrt(psi))
  y <- sapply(seq_along(items), function(j)
    findInterval(lam[j] * eta + rnorm(n), C$tau * sqrt(lam[j]^2 + 1)))
  d <- as.data.frame(y); names(d) <- items; d$g <- lab; d
}
gen <- function() rbind(gen1(C$n[1], 0, 1, "a"), gen1(C$n[2], C$mu, C$psi, "b"))
LV <- list(configural = NULL, thresholds = "thresholds", metric = c("thresholds", "loadings"),
           scalar = c("thresholds", "loadings", "intercepts"),
           strict = c("thresholds", "loadings", "intercepts", "residuals"))
set.seed(1); d0 <- gen()
syn <- lapply(LV, function(ge) {
  args <- list(configural.model = paste("f =~", paste(items, collapse = " + ")), data = d0, group = "g",
               ordered = items, parameterization = "theta", estimator = "WLSMV",
               ID.fac = "std.lv", ID.cat = "Wu.Estabrook.2016", return.fit = FALSE)
  if (!is.null(ge)) args$group.equal <- ge
  as.character(do.call(measEq.syntax, args))
})
fitq <- function(s, d) {   # unscaled DWLS chisq == the "chisq" permuteMeasEq permutes for a WLSMV fit
  f <- try(suppressWarnings(cfa(s, data = d, group = "g", group.label = c("a", "b"), ordered = items,
                                parameterization = "theta", estimator = "DWLS", se = "none")), silent = TRUE)
  if (inherits(f, "try-error") || !lavInspect(f, "converged")) return(NA_real_)
  as.numeric(fitMeasures(f, "chisq"))
}
one <- function(r) {
  set.seed(100000 + r)
  d <- gen()
  if (any(sapply(split(d[items], d$g), function(x) any(sapply(x, function(v) length(unique(v)) < 4))))) return(rep(NA, 10))
  full <- lapply(syn, function(s) try(suppressWarnings(cfa(s, data = d, group = "g", group.label = c("a", "b"),
            ordered = items, parameterization = "theta", estimator = "WLSMV")), silent = TRUE))
  if (any(sapply(full, function(f) inherits(f, "try-error") || !lavInspect(f, "converged")))) return(rep(NA, 10))
  obs <- sapply(full, function(f) as.numeric(fitMeasures(f, "chisq")))
  ppar <- c(as.numeric(fitMeasures(full[[1]], "pvalue.scaled")),
            sapply(2:5, function(k) { tt <- try(lavTestLRT(full[[k - 1]], full[[k]]), silent = TRUE)
                                      if (inherits(tt, "try-error")) NA else tt[2, "Pr(>Chisq)"] }))
  pm <- t(sapply(seq_len(nperm), function(b) { dd <- d; dd$g <- sample(dd$g); sapply(syn, fitq, d = dd) }))
  dobs <- c(obs[1], diff(obs)); dpm <- cbind(pm[, 1], t(apply(pm, 1, diff)))
  pperm <- sapply(1:5, function(k) mean(dpm[, k] >= dobs[k], na.rm = TRUE))
  c(pperm, ppar)
}
t0 <- Sys.time()
res <- do.call(rbind, mclapply(seq_len(nrep), one, mc.cores = cores))
colnames(res) <- c(paste0("perm_", names(LV)), paste0("param_", names(LV)))
write.csv(res, out, row.names = FALSE)
ok <- res[complete.cases(res), , drop = FALSE]
cat(sprintf("cond=%s usable reps=%d/%d nperm=%d elapsed=%.1f min\n", cond, nrow(ok), nrep, nperm,
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("rejection rate at .05 (nominal .05):\n"); print(round(colMeans(ok < 0.05), 3))
