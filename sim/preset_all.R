source(here::here("sim", "core.R"))
source(here::here("sim", "settings.R"))
scale <- scales[["0-27"]]
sz <- sizes$mixed
fixed <- best_cut("bell", 1.6, scale)
review <- function(K, preset) {
  n1 <- sample(sz$n1, K, TRUE)
  n0 <- sample(sz$n0, K, TRUE)
  d <- rnorm(K, 1.6, 0.3)
  z <- vapply(seq_len(K), function(i) {
    unlist(draw_whole(1, n1[i], n0[i], curves("bell", d[i], scale), "best sum", if (preset) fixed)[1:4])
  }, numeric(4))
  b <- bivariate(z[1, ], n1, z[2, ], n0)[, 1]
  c(b - rowMeans(z[3:4, ]), c(mean(z[1, ] / n1), mean(z[2, ] / n0)) - rowMeans(z[3:4, ]))
}
jobs <- expand.grid(part = 1:9, preset = c(TRUE, FALSE))
out <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  set.seed(9100 + j)
  t(replicate(1350, review(15, jobs$preset[j])))
}, mc.cores = min(9, parallel::detectCores()))
for (p in c(TRUE, FALSE)) {
  m <- 100 * do.call(rbind, out[jobs$preset == p])
  cat(sprintf(
    "%-8s cutoffs, %d reviews  bivariate %.2f and %.2f  uncorrected average %.2f and %.2f  largest Monte Carlo error %.2f\n",
    if (p) "preset" else "selected", nrow(m), mean(m[, 1]), mean(m[, 2]), mean(m[, 3]), mean(m[, 4]), max(apply(m, 2, sd)) / sqrt(nrow(m))
  ))
}
