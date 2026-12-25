library(parallel)
code <- here::here("sim")
load_code <- function(code) for (f in c("core.R", "settings.R", "one_review.R")) source(file.path(code, f))
load_code(code)
all_settings <- c(settings, mixed_settings, review_settings)
need <- tables_needed(all_settings)
seed_of <- function(key) Reduce(function(h, u) (h * 131 + u) %% 2147483629, utf8ToInt(key), 8100)
cl <- makeCluster(detectCores())
invisible(clusterCall(cl, load_code, code))
tabs <- parLapplyLB(cl, seq_len(nrow(need)), function(i, need, seed_of) {
  x <- need[i, ]
  set.seed(seed_of(x$key))
  excess_table(x$n1, x$n0, x$scale, x$rule, if (x$scale == "continuous") 4000 else 20000)
}, need, seed_of, chunk.size = 1)
names(tabs) <- need$key

flat <- vapply(tabs, function(q) !all(rising(q)), NA)
stopifnot(!any(flat))
slopes <- t(vapply(tabs, slope_range, numeric(2)))
cat("Tables in which J does not increase strictly over the grid:", sum(flat), "\n")
low <- need[which.min(slopes[, 1]), ]
cat(sprintf("%d study sizes, scales and rules. Slope of the excess from %.3f to %.3f\n", nrow(need), min(slopes[, 1]), max(slopes[, 2])))
cat("Steepest in", low$key, "\n")
cat(sprintf("Study types with a slope below -1 somewhere: %d. Above 1: %d\n", sum(slopes[, 1] <= -1), sum(slopes[, 2] >= 1)))

clusterExport(cl, c("tabs", "all_settings"))
got <- do.call(rbind, parLapplyLB(cl, seq_along(all_settings), function(j) {
  s <- all_settings[[j]]
  set.seed(8400 + j)
  do.call(rbind, lapply(1:200, function(r) {
    sz <- sizes[[s$size]]
    n1 <- sample(sz$n1, s$K, TRUE)
    n0 <- sample(sz$n0, s$K, TRUE)
    q <- tabs[table_key(n1, n0, s, study_rules(s$assumed_rule, s$K))]
    printed <- runif(1, 0.05, 0.98)
    e <- function(J) mean(vapply(q, function(x) {
      d <- d_at(x, J)
      approx(d_grid, x[, 1], d)$y + approx(d_grid, x[, 2], d)$y
    }, 0))
    ends <- vapply(c(0, printed, 1), function(J) {
      for (k in 1:200) {
        new <- printed - e(J)
        if (abs(new - J) < 1e-8) break
        J <- new
      }
      c(new, k)
    }, numeric(2))
    root <- uniroot(function(J) J + e(J) - printed, c(-1.5, 2), tol = 1e-10)$root
    c(spread = max(abs(ends[1, ] - root)), steps = max(ends[2, ]), usual = ends[2, 2])
  }))
}))
cat(sprintf("%d reviews with a printed J from 0.05 to 0.98, three starting values each. Largest gap to a root finder %.1e, most steps %d, most from the printed value %d\n",
  nrow(got), max(got[, "spread"]), max(got[, "steps"]), max(got[, "usual"])))
stopCluster(cl)
