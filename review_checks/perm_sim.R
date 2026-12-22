# Review check: Type I error of the pipeline's permutation tests (unscaled DWLS chisq /
# delta-chisq under group-label permutation, Wu-Estabrook ladder, theta, std.lv) when
# STRICT invariance holds exactly but the groups differ in latent mean/variance.
# Compared with the scaled (WLSMV) parametric tests on the same data.
#
# Usage (one chunk of one design cell; no participant data is read):
#   Rscript perm_sim.R <control|gp_en|val_gp> <3|5|10 items> <first rep> <n reps> <n perms> <cores> <out.csv>
# Every replicate sets its own seed from the cell and the replicate number, so results do not
# depend on how replicates are split into chunks or on the number of cores.
# Summarise all chunks with perm_sim_summary.R.
suppressMessages({library(lavaan); library(semTools); library(parallel)})
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 7)
cond <- a[1]; nitems <- as.integer(a[2]); first <- as.integer(a[3]); nrep <- as.integer(a[4])
nperm <- as.integer(a[5]); cores <- as.integer(a[6]); out <- a[7]
stopifnot(cond %in% c("control", "gp_en", "val_gp"), nitems %in% c(3, 5, 10))
cell <- 3 * (match(nitems, c(5, 3, 10)) - 1) + match(cond, c("control", "gp_en", "val_gp"))
items <- paste0("y", seq_len(nitems))
lam <- c(0.7, 1.4, 0.9, 0.9, 1.0, 0.8, 1.1, 1.2, 0.9, 1.0)[seq_len(nitems)]   # first five = original design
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
NAMES <- c(paste0("perm_", names(LV)), paste0("param_", names(LV)), paste0("nperm_ok_", names(LV)))
row <- function(r, status, v = rep(NA_real_, 15)) cbind(
  data.frame(cond = cond, nitems = nitems, rep = r, seed = 100000 * cell + r, nperm = nperm, status = status),
  as.data.frame(as.list(setNames(v, NAMES))))
one <- function(r) {
  set.seed(100000 * cell + r)
  d <- gen()
  if (any(sapply(split(d[items], d$g), function(x) any(sapply(x, function(v) length(unique(v)) < 4)))))
    return(row(r, "empty_category"))
  full <- lapply(syn, function(s) try(suppressWarnings(cfa(s, data = d, group = "g", group.label = c("a", "b"),
            ordered = items, parameterization = "theta", estimator = "WLSMV")), silent = TRUE))
  if (any(sapply(full, function(f) inherits(f, "try-error") || !lavInspect(f, "converged"))))
    return(row(r, "nonconverged"))
  obs <- sapply(full, function(f) as.numeric(fitMeasures(f, "chisq")))
  ppar <- c(as.numeric(fitMeasures(full[[1]], "pvalue.scaled")),
            sapply(2:5, function(k) { tt <- try(suppressWarnings(lavTestLRT(full[[k - 1]], full[[k]])), silent = TRUE)
                                      if (inherits(tt, "try-error")) NA else tt[2, "Pr(>Chisq)"] }))
  pm <- t(sapply(seq_len(nperm), function(b) { dd <- d; dd$g <- sample(dd$g); sapply(syn, fitq, d = dd) }))
  dobs <- c(obs[1], diff(obs)); dpm <- cbind(pm[, 1], t(apply(pm, 1, diff)))
  pperm <- sapply(1:5, function(k) mean(dpm[, k] >= dobs[k], na.rm = TRUE))
  # three items: the configural model is saturated (df = 0), so there is nothing to test
  if (nitems == 3) { pperm[1] <- NA; ppar[1] <- NA }
  row(r, "ok", c(pperm, ppar, colSums(!is.na(dpm))))
}
t0 <- Sys.time()
reps <- seq(first, length.out = nrep)
res <- mclapply(reps, one, mc.cores = cores, mc.preschedule = FALSE)
bad <- !vapply(res, is.data.frame, logical(1))
if (any(bad)) { print(res[bad]); stop("replicates failed: ", paste(reps[bad], collapse = " "), call. = FALSE) }
res <- do.call(rbind, res)
write.csv(res, paste0(out, ".part"), row.names = FALSE)      # rename only when complete, so a
stopifnot(file.rename(paste0(out, ".part"), out))            # killed job leaves no finished-looking file
cat(sprintf("cond=%s items=%d reps=%d-%d ok=%d nperm=%d cores=%d elapsed=%.1f min\n", cond, nitems, first,
            first + nrep - 1L, sum(res$status == "ok"), nperm, cores, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
