suppressPackageStartupMessages(library(lme4))

d_grid <- seq(0.2, 3.4, 0.2)
scales <- list(
  "0-27" = list(edges = 1:27 - 0.5, mean = 5, sd = 4),
  "0-12" = list(edges = 1:12 - 0.5, mean = 2.5, sd = 2),
  "0-27, lower scores" = list(edges = 1:27 - 0.5, mean = 3, sd = 3),
  "0-27, higher scores" = list(edges = 1:27 - 0.5, mean = 7, sd = 5),
  continuous = list(edges = NULL, mean = 0, sd = 1)
)
rules <- c("best sum", "corner", "sens 90")

power_cdf <- function(z, b) 0.5 + sign(z) * pgamma((abs(z) * sqrt(gamma(3 / b) / gamma(1 / b)))^b, 1 / b) / 2
power_pair <- function(x, m, s, shift, b) list(F0 = power_cdf((x - m) / s, b), F1 = power_cdf((x - m) / s - shift, b))

same_peak <- function(d, scale, b) {
  if (d <= 0) return(d)
  x <- scale$edges
  top <- function(f) max(f$F0 - f$F1)
  goal <- top(curves("bell", d, scale))
  uniroot(function(u) top(power_pair(x, scale$mean, scale$sd, u, b)) - goal, c(0, 12), tol = 1e-9)$root
}

curves <- function(shape, d, scale, x = scale$edges) {
  m <- scale$mean
  s <- scale$sd
  g <- function(mu, sd) pgamma(x, (mu / sd)^2, rate = mu / sd^2)
  switch(shape,
    bell = list(F0 = pnorm(x, m, s), F1 = pnorm(x, m + s * d, s)),
    skewed = list(F0 = g(m, s), F1 = g(m + s * d, 1.25 * s)),
    unequal = list(F0 = pnorm(x, m, s), F1 = pnorm(x, m + s * d, 1.5 * s)),
    flat = power_pair(x, m, s, same_peak(d, scale, 6), 6),
    sharp = power_pair(x, m, s, same_peak(d, scale, 0.7), 0.7),
    humped = list(
      F0 = pnorm(x, m, s),
      F1 = (pnorm(x, m + s * (d - 1), 0.75 * s) + pnorm(x, m + s * (d + 1), 0.75 * s)) / 2
    )
  )
}

pick <- function(se, sp, rule) {
  if (rule == "sens 90") return(pmax(rowSums(se >= 0.9 - 1e-9), 1L))
  score <- if (rule == "best sum") se + sp else -(1 - se)^2 - (1 - sp)^2
  max.col(round(score, 10), ties.method = "random")
}

best_cut <- function(shape, d, scale, rule = "best sum") {
  if (is.null(scale$edges)) return(d / 2)
  f <- curves(shape, d, scale)
  score <- if (rule == "corner") -f$F1^2 - (1 - f$F0)^2 else f$F0 - f$F1
  if (rule == "sens 90") return(max(which(1 - f$F1 >= 0.9), 1L))
  which.max(score)
}

draw_whole <- function(M, n1, n0, f, rule, preset = NULL) {
  above <- function(n, F) {
    x <- rmultinom(M, n, diff(c(0, F, 1)))
    n - t(matrix(apply(x, 2, cumsum), ncol = M)[seq_along(F), , drop = FALSE])
  }
  tp <- above(n1, f$F1)
  fp <- above(n0, f$F0)
  k <- if (is.null(preset)) pick(tp / n1, 1 - fp / n0, rule) else rep(preset, M)
  i <- cbind(seq_len(M), k)
  list(tp = tp[i], tn = n0 - fp[i], true_se = 1 - f$F1[k], true_sp = f$F0[k], k = k, all_tp = tp, all_fp = fp)
}

draw_smooth <- function(n1, n0, d, rule, preset = NULL) {
  x <- c(rnorm(n1, d), rnorm(n0))
  if (is.null(preset)) {
    o <- order(x)
    case <- o <= n1
    se <- 1 - cumsum(c(FALSE, case)) / n1
    sp <- cumsum(c(FALSE, !case)) / n0
    k <- pick(t(se), t(sp), rule) - 1
    cut <- if (k == 0) x[o[1]] - 1e-9 else mean(x[o[c(k, min(k + 1, n1 + n0))]])
  } else {
    cut <- preset
  }
  list(
    tp = sum(x[seq_len(n1)] > cut), tn = sum(x[-seq_len(n1)] <= cut),
    true_se = pnorm(d - cut), true_sp = pnorm(cut), cut = cut
  )
}

excess_table <- function(n1, n0, scale_name, rule, M) {
  scale <- scales[[scale_name]]
  t(vapply(d_grid, function(d) {
    if (scale_name == "continuous") {
      z <- replicate(M, unlist(draw_smooth(n1, n0, d, rule)[1:4]))
      a <- z[1, ] / n1 - z[3, ]
      b <- z[2, ] / n0 - z[4, ]
      return(c(mean(a), mean(b), mean(z[3, ] + z[4, ]) - 1, var(a), var(b), cov(a, b)))
    }
    f <- curves("bell", d, scale)
    z <- draw_whole(M, n1, n0, f, rule)
    k <- best_cut("bell", d, scale, rule)
    fixed_se <- mean(z$all_tp[, k]) / n1 - 1 + f$F1[k]
    fixed_sp <- 1 - mean(z$all_fp[, k]) / n0 - f$F0[k]
    c(
      mean(z$tp / n1 - z$true_se) - fixed_se, mean(z$tn / n0 - z$true_sp) - fixed_sp,
      mean(z$true_se + z$true_sp) - 1,
      var(z$tp / n1 - z$true_se), var(z$tn / n0 - z$true_sp), cov(z$tp / n1 - z$true_se, z$tn / n0 - z$true_sp)
    )
  }, numeric(6)))
}

rising <- function(q) q[, 3] > c(-Inf, cummax(q[, 3])[-nrow(q)])
d_at <- function(q, J) {
  up <- rising(q)
  approx(q[up, 3], d_grid[up], J, rule = 2)$y
}
slope_range <- function(q) {
  up <- rising(q)
  J <- approx(d_grid[up], q[up, 3], d_grid)$y
  range(diff(q[, 1] + q[, 2]) / diff(J), na.rm = TRUE)
}
excess <- function(se, sp, picked, tabs) {
  if (!any(picked)) return(matrix(0, length(se), 2))
  J <- mean(se + sp - 1)
  for (r in 1:30) {
    e <- t(vapply(tabs, function(q) {
      d <- d_at(q, J)
      c(approx(d_grid, q[, 1], d)$y, approx(d_grid, q[, 2], d)$y)
    }, numeric(2))) * picked
    new <- mean(se + sp - 1 - rowSums(e))
    if (abs(new - J) < 1e-8) return(e)
    J <- new
  }
  warning("the steps for the pooled J did not settle")
  e
}

noise_range <- function(cse, csp, n1, n0, picked, tabs) {
  K <- length(cse)
  m <- c(mean(cse), mean(csp))
  p <- pmin(pmax(m, 0.01), 0.99)
  J <- sum(m) - 1
  at <- function(q, col, J) approx(d_grid, q[, col], d_at(q, J))$y
  V <- matrix(0, 2, 2)
  slope <- c(0, 0)
  for (i in seq_len(K)) {
    if (picked[i]) {
      q <- tabs[[i]]
      v <- vapply(4:6, function(col) at(q, col, J), 0)
      V <- V + matrix(v[c(1, 3, 3, 2)], 2)
      slope <- slope + vapply(1:2, function(col) at(q, col, J + 0.05) - at(q, col, J - 0.05), 0) / 0.1
    } else {
      V <- V + diag(p * (1 - p) / c(n1[i], n0[i]))
    }
  }
  slope <- slope / K
  A <- diag(2) - outer(slope, c(1, 1)) / (1 + sum(slope))
  s <- sqrt(diag(A %*% (V / K^2) %*% t(A)))
  cbind(m, m - qnorm(0.975) * s, m + qnorm(0.975) * s)
}

t_pool <- function(y, w = rep(1, length(y))) {
  w <- w / sum(w)
  k <- length(y)
  m <- sum(w * y)
  h <- if (k > 1) qt(0.975, k - 1) * sqrt(sum(w * (y - m)^2) / (k - 1)) else NA
  c(m, m - h, m + h)
}

dl_tau2 <- function(y, v) {
  u <- 1 / v
  q <- sum(u * (y - sum(u * y) / sum(u))^2)
  max(0, (q - length(y) + 1) / (sum(u) - sum(u^2) / sum(u)))
}

usual_weights <- function(y, printed, n) {
  p <- (printed * n + 0.5) / (n + 1)
  v <- p * (1 - p) / n
  w <- 1 / (v + dl_tau2(y, v))
  m <- sum(w * y) / sum(w)
  m + c(0, -1, 1) * qnorm(0.975) / sqrt(sum(w))
}

pooled_weights <- function(y, n) {
  p <- min(max(sum(n * y) / sum(n), 0.01), 0.99)
  v <- p * (1 - p) / n
  1 / (v + dl_tau2(y, v))
}

bivariate <- function(tp, n1, tn, n0) {
  k <- length(tp)
  long <- data.frame(
    y = c(tp, tn), n = c(n1, n0), study = factor(rep(seq_len(k), 2)),
    g = factor(rep(c("se", "sp"), each = k), levels = c("se", "sp"))
  )
  fit <- suppressMessages(suppressWarnings(glmer(
    cbind(y, n - y) ~ 0 + g + (0 + g | study), long, binomial,
    control = glmerControl(optimizer = "bobyqa")
  )))
  b <- fixef(fit)
  s <- sqrt(diag(as.matrix(vcov(fit))))
  rbind(plogis(b[1] + c(0, -1, 1) * qnorm(0.975) * s[1]), plogis(b[2] + c(0, -1, 1) * qnorm(0.975) * s[2]))
}

ruecker <- function(tp, n1, tn, n0) {
  x <- cbind(tp, n1 - tp, tn, n0 - tn)
  if (any(x == 0)) x <- x + 0.1
  se <- x[, 1] / (x[, 1] + x[, 2])
  sp <- x[, 3] / (x[, 3] + x[, 4])
  w <- 1 / rowSums(1 / x)
  slope <- sp * (1 - sp) / (se * (1 - se))
  a <- weighted.mean(qlogis(se) - slope * qlogis(1 - sp), w)
  b <- exp(weighted.mean(log(slope), w))
  fpr <- seq(0.001, 0.999, 0.001)
  s <- plogis(a + b * qlogis(fpr))
  i <- which.max(s - fpr)
  rbind(c(s[i], NA, NA), c(1 - fpr[i], NA, NA))
}

threshold_model <- function(rows, used, random = "(1 | study)") {
  p <- ifelse(rows$x == 0 | rows$x == rows$n, (rows$x + 0.5) / (rows$n + 1), rows$x / rows$n)
  rows$y <- qlogis(p)
  rows$w <- rows$n * p * (1 - p)
  rows$w <- rows$w / mean(rows$w)
  rows$case <- as.numeric(rows$g == "case")
  rows$well <- 1 - rows$case
  form <- as.formula(paste("y ~ 0 + case + case:cut + well + well:cut +", random))
  fit <- suppressMessages(suppressWarnings(lmer(form, rows, weights = w)))
  b <- fixef(fit)
  V <- as.matrix(vcov(fit))
  one <- function(i, sign) {
    eta <- b[i[1]] + b[i[2]] * used
    p <- plogis(eta)
    grad <- c(mean(p * (1 - p)), mean(p * (1 - p) * used))
    s <- sqrt(drop(t(grad) %*% V[i, i] %*% grad))
    m <- if (sign > 0) mean(p) else 1 - mean(p)
    m + c(0, -1, 1) * qnorm(0.975) * s
  }
  rbind(one(c("case", "case:cut"), -1), one(c("well", "cut:well"), 1))
}
