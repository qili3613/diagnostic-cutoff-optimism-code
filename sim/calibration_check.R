library(parallel)
code <- here::here("sim")
load_code <- function(code) for (f in c("core.R", "settings.R", "one_review.R")) source(file.path(code, f))
load_code(code)
all <- c(settings, mixed_settings, review_settings)
fits <- all[vapply(all, `[[`, "", "group") == "fits"]

cl <- makeCluster(max(1, detectCores()))
invisible(clusterCall(cl, load_code, code))
seed_of <- function(key) Reduce(function(h, u) (h * 131 + u) %% 2147483629, utf8ToInt(key), 8100)
need <- tables_needed(fits)
need <- need[order(need$scale != "continuous"), ]
tabs <- parLapplyLB(cl, seq_len(nrow(need)), function(i, need, seed_of) {
  x <- need[i, ]
  set.seed(seed_of(x$key))
  excess_table(x$n1, x$n0, x$scale, x$rule, if (x$scale == "continuous") 4000 else 20000)
}, need, seed_of, chunk.size = 1)
stopCluster(cl)
names(tabs) <- need$key

at_d <- function(q, col, d) approx(d_grid, q[, col], d, rule = 2)$y
at_J <- function(q, col, J) at_d(q, col, d_at(q, J))

limit_bias <- function(s) {
  sz <- sizes[[s$size]]
  g <- expand.grid(n1 = sz$n1, n0 = sz$n0, rule = unique(study_rules(s$rule, 3)), stringsAsFactors = FALSE)
  z <- qnorm((seq_len(400) - 0.5) / 400)
  u <- log(sz$n1)
  m <- mean(u)
  v <- sqrt(mean((u - m)^2))
  fixed <- best_cut(s$shape, s$sep, scales[[s$scale]], if (s$rule == "mixed") "best sum" else s$rule)
  row <- lapply(seq_len(nrow(g)), function(i) {
    q <- tabs[[table_key(g$n1[i], g$n0[i], s, g$rule[i])]]
    d <- s$sep + s$spread * (s$link * (log(g$n1[i]) - m) / v + sqrt(1 - s$link^2) * z)
    share <- switch(s$preset, none = 1, big = as.numeric(g$n1[i] < 40), 8 / 15)
    J_preset <- if (share == 1) 0 else mean(vapply(d, function(x) {
      f <- curves("bell", x, scales[[s$scale]])
      f$F0[fixed] - f$F1[fixed]
    }, 0))
    list(
      q = q, share = share, b = share * c(mean(at_d(q, 1, d)), mean(at_d(q, 2, d))),
      J = share * mean(at_d(q, 3, d)) + (1 - share) * J_preset
    )
  })
  b <- rowMeans(vapply(row, `[[`, c(0, 0), "b"))
  J0 <- mean(vapply(row, `[[`, 0, "J"))
  e <- function(J) rowMeans(vapply(row, function(r) r$share * c(at_J(r$q, 1, J), at_J(r$q, 2, J)), c(0, 0)))
  J <- uniroot(function(J) J + sum(e(J)) - J0 - sum(b), c(-0.5, 1.5), tol = 1e-12)$root
  100 * c(b - e(J0), b - e(J))
}
r <- t(vapply(fits, limit_bias, numeric(4)))
colnames(r) <- c("term_se", "term_sp", "bias_se", "bias_sp")
cat("Calibration term and limit of the bias, percentage points\n")
print(round(r, 3))
cat("largest term", max(abs(r[, 1:2])), "largest bias", max(abs(r[, 3:4])), "\n")

x <- do.call(rbind, lapply(c("main", "mixed", "review"), function(f) do.call(rbind, lapply(list.files(file.path(code, f), "^setting_.*rds$", full.names = TRUE), readRDS))))
x <- x[x$method == "new, noise range" & x$setting %in% names(fits), ]
k <- split(x, list(x$setting, x$part), drop = TRUE)
z <- vapply(k, function(q) {
  gap <- 100 * (q$est - q$target)
  (mean(gap) - r[q$setting[1], if (q$part[1] == "sensitivity") "bias_se" else "bias_sp"]) / (sd(gap) / sqrt(length(gap)))
}, 0)
cat(sprintf("\nSimulated bias against the limit, %d results: largest gap %.1f standard errors, %d above 2\n", length(z), max(abs(z)), sum(abs(z) > 2)))
ratio <- vapply(k, function(q) sqrt(mean(((q$hi - q$lo) / (2 * qnorm(0.975)))^2)) / sd(q$est - q$target), 0)
cat("\nModel-based standard error divided by the observed one,", length(ratio), "results\n")
print(round(sort(ratio), 3))

set.seed(8900)
use <- tabs[grepl("0-27|best sum$", names(tabs)) & grepl("best sum", names(tabs))]
gap <- replicate(500, {
  q <- use[sample(length(use), 15, TRUE)]
  e <- function(J) rowMeans(vapply(q, function(x) c(at_J(x, 1, J), at_J(x, 2, J)), c(0, 0)))
  y <- c(runif(1, 0.7, 0.9), runif(1, 0.7, 0.9))
  solve_for <- function(y) {
    J <- uniroot(function(J) J + sum(e(J)) - sum(y) + 1, c(-1, 1.5), tol = 1e-14)$root
    list(J = J, theta = y - e(J))
  }
  a <- solve_for(y)
  move <- c(1e-6, -0.4e-6)
  slope <- (e(a$J + 1e-6) - e(a$J - 1e-6)) / 2e-6
  A <- diag(2) - outer(slope, c(1, 1)) / (1 + sum(slope))
  max(abs((solve_for(y + move)$theta - a$theta) - A %*% move)) / 1e-6
})
cat(sprintf("\nMatrix A against the change in the estimate, 500 reviews: median gap %.1e, 95%% below %.1e\n", median(gap), quantile(gap, 0.95)))
