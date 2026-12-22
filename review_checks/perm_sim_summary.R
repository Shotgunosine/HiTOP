# Combine the perm_sim.R chunks, check that the design is complete, and tabulate rejection rates.
#   Rscript perm_sim_summary.R <chunk dir> <output dir> [expected reps per cell = 1000] [expected perms = 1000]
a <- commandArgs(trailingOnly = TRUE)
want <- if (length(a) >= 3) as.integer(a[3]) else 1000L
wantp <- if (length(a) >= 4) as.integer(a[4]) else 1000L
f <- list.files(a[1], pattern = "[.]csv$", full.names = TRUE)
d <- do.call(rbind, lapply(f, read.csv))
d <- d[order(d$nitems, match(d$cond, c("control", "gp_en", "val_gp")), d$rep), ]
problems <- character()
if (anyDuplicated(d[c("cond", "nitems", "rep")])) problems <- c(problems, "duplicate replicates")
if (any(d$nperm != wantp)) problems <- c(problems, "unexpected permutation count (pilot files mixed in?)")
for (n in c(3, 5, 10)) for (g in c("control", "gp_en", "val_gp")) {
  miss <- setdiff(seq_len(want), d$rep[d$cond == g & d$nitems == n])
  if (length(miss)) problems <- c(problems, sprintf("%s, %d items: %d replicates missing", g, n, length(miss)))
}
lev <- c("configural", "thresholds", "metric", "scalar", "strict")
rate <- function(x) {
  x <- x[!is.na(x)]; if (!length(x)) return(NULL)
  ci <- binom.test(sum(x), length(x))$conf.int
  data.frame(n = length(x), rejected = sum(x), rate = mean(x), ci_lower = ci[1], ci_upper = ci[2])
}
out <- list()
for (n in unique(d$nitems)) for (g in unique(d$cond)) {
  s <- d[d$nitems == n & d$cond == g, ]; k <- s[s$status == "ok", ]
  if (!nrow(k)) next
  for (test in c("perm", "param")) {
    P <- as.matrix(k[paste0(test, "_", lev)])
    add <- function(level, x) { r <- rate(x); if (!is.null(r)) out[[length(out) + 1]] <<- cbind(
      data.frame(nitems = n, cond = g, test = test, level = level, n_total = nrow(s)), r) }
    for (l in seq_along(lev)) add(lev[l], P[, l] < .05)
    # share of truly invariant data sets that would NOT pass every testable level through strict
    add("any_level", apply(P, 1, function(v) any(v < .05, na.rm = TRUE)))
  }
}
out <- do.call(rbind, out)
dir.create(a[2], showWarnings = FALSE, recursive = TRUE)
write.csv(d, file.path(a[2], "replicates.csv"), row.names = FALSE)
write.csv(out, file.path(a[2], "rejection_rates.csv"), row.names = FALSE)
cat("replicate status:\n"); print(table(paste(d$nitems, d$cond), d$status))
ok <- d[d$status == "ok", ]
cat("\nsmallest number of usable permutations, by level:\n"); print(sapply(ok[paste0("nperm_ok_", lev)], min))
cat("\nrejection rates at .05:\n"); out[c("rate", "ci_lower", "ci_upper")] <- round(out[c("rate", "ci_lower", "ci_upper")], 4)
options(width = 150); print(out, row.names = FALSE)
if (length(problems)) { cat("\nINCOMPLETE OR INCONSISTENT:\n", paste0("  - ", problems, "\n"), sep = ""); quit(status = 1) }
cat("\nComplete: every cell has replicates 1 to", want, "at", wantp, "permutations.\n")
