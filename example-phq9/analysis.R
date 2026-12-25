library(parallel)
code <- here::here("sim", "core.R")
source(code)
x <- read.csv(here::here("example-phq9", "scores.csv"))
stopifnot(x$score == 0:27, x$all == x$sick + x$well, sum(x$sick) == 4541, sum(x$well) == 39962)
curve <- function(shift = 0) {
  s <- pmin(pmax(x$score + shift, 0), 27)
  sick <- tapply(x$sick, factor(s, 0:27), sum, default = 0)
  list(F0 = cumsum(x$well)[1:27] / sum(x$well), F1 = unname(cumsum(sick)[1:27] / sum(sick)))
}
f <- curve()
J <- f$F0 - f$F1
cat(sprintf("Step 1. Best cutoff %d or higher, sensitivity %.1f, specificity %.1f\n", which.max(J), 100 * (1 - f$F1[8]), 100 * f$F0[8]))

cl <- makeCluster(min(10, detectCores()))
clusterExport(cl, c("code", "x", "curve", "f"))
invisible(clusterEvalQ(cl, source(code)))

printed <- data.frame(
  n = c(100, 200, 500, 1000), se = c(6.4, 4.9, 2.2, 1.8), se_err = c(1.4, 1.2, 0.8, 0.6) / 3.92,
  sp = c(0.6, -0.3, 0, -0.6), sp_err = c(1.2, 1.0, 0.7, 0.7) / 3.92
)
cat("\nGaps against 8 or higher, in points, then the share of the excess at the cutoff used\n")
for (r in seq_len(nrow(printed))) {
  n <- printed$n[r]
  z <- do.call(rbind, parLapply(cl, 1:20000, function(i, n) {
    set.seed(8.4e6 + 1e5 * match(n, c(100, 200, 500, 1000)) + i)
    n1 <- max(1, rbinom(1, n, 4541 / 44503))
    q <- draw_whole(1, n1, n - n1, f, "best sum")
    c(q$tp / n1, q$tn / (n - n1), q$true_se, q$true_sp, n1)
  }, n))
  gap <- 100 * (colMeans(z[, 1:2]) - c(1 - f$F1[8], f$F0[8]))
  own <- 100 * apply(z[, 1:2] - z[, 3:4], 2, sd) / sqrt(nrow(z))
  far <- (gap - unlist(printed[r, c("se", "sp")])) / sqrt(unlist(printed[r, c("se_err", "sp_err")])^2 + own^2)
  e <- 100 * colMeans(z[, 1:2] - z[, 3:4])
  cat(sprintf(
    "%5d people. Ours %5.2f and %5.2f, printed %4.1f and %4.1f, standard errors apart %4.1f and %4.1f. Excess %.2f and %.2f, share %.1f%%\n",
    n, gap[1], gap[2], printed$se[r], printed$sp[r], far[1], far[2], e[1], e[2], 100 * e[1] / sum(e)
  ))
}

n <- c(100, 134, 194, 386, 500)
size <- data.frame(n1 = round(n / 10), n0 = n - round(n / 10))
tabs <- parLapply(cl, seq_along(n), function(i, size) {
  set.seed(8450 + i)
  excess_table(size$n1[i], size$n0[i], "0-27", "best sum", 20000)
}, size)

review <- function(r, size, tabs, vary, seed) {
  set.seed(seed + r)
  k <- sample(nrow(size), 15, TRUE)
  n1 <- size$n1[k]
  n0 <- size$n0[k]
  z <- t(vapply(1:15, function(i) {
    g <- if (vary) curve(sample(-2:2, 1)) else f
    unlist(draw_whole(1, n1[i], n0[i], g, "best sum")[c("tp", "tn", "true_se", "true_sp")])
  }, numeric(4)))
  se <- z[, 1] / n1
  sp <- z[, 2] / n0
  who <- rep(TRUE, 15)
  e <- excess(se, sp, who, tabs[k])
  a <- se - e[, 1]
  b <- sp - e[, 2]
  est <- list(
    "New, noise range" = noise_range(a, b, n1, n0, who, tabs[k]),
    "New, t interval" = rbind(t_pool(a), t_pool(b)),
    "Equal weights, no correction" = rbind(t_pool(se), t_pool(sp)),
    "Bivariate model" = tryCatch(bivariate(z[, 1], n1, z[, 2], n0), error = function(err) matrix(NA_real_, 2, 3)),
    "Summary curve 2010" = ruecker(z[, 1], n1, z[, 2], n0)
  )
  target <- colMeans(z[, 3:4])
  do.call(rbind, lapply(names(est), function(m) data.frame(
    method = m, part = c("sensitivity", "specificity"), est = est[[m]][, 1], lo = est[[m]][, 2], hi = est[[m]][, 3], target = target
  )))
}
for (vary in c(FALSE, TRUE)) {
  z <- do.call(rbind, parLapply(cl, 1:2000, review, size, tabs, vary, if (vary) 8.6e6 else 8.5e6))
  cat(if (vary) "\nStep 3, studies differ\n" else "\nStep 3, one population\n")
  out <- do.call(rbind, lapply(split(z, list(factor(z$method, unique(z$method)), z$part)), function(q) data.frame(
    method = q$method[1], part = q$part[1], failed = sum(is.na(q$est)), truth = 100 * mean(q$target),
    off = 100 * mean(q$est - q$target, na.rm = TRUE), error = 100 * sqrt(mean((q$est - q$target)^2, na.rm = TRUE)),
    coverage = 100 * mean(q$lo <= q$target & q$target <= q$hi, na.rm = TRUE), width = 100 * mean(q$hi - q$lo, na.rm = TRUE)
  )))
  num <- vapply(out, is.double, TRUE)
  out[num] <- lapply(out[num], round, 2)
  print(out, row.names = FALSE)
}
stopCluster(cl)
