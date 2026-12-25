one_review <- function(s, tabs, rivals = TRUE) {
  scale <- scales[[s$scale]]
  sz <- sizes[[s$size]]
  K <- s$K
  n1 <- sample(sz$n1, K, TRUE)
  n0 <- sample(sz$n0, K, TRUE)
  d <- rnorm(K, s$sep, s$spread)
  if (s$link != 0) {
    u <- log(sz$n1)
    u <- (log(n1) - mean(u)) / sqrt(mean((u - mean(u))^2))
    d <- s$sep + s$link * s$spread * u + sqrt(1 - s$link^2) * (d - s$sep)
  }
  picked <- switch(s$preset,
    none = rep(TRUE, K),
    big = n1 < 40,
    seq_len(K) > K / 2
  )
  label <- picked
  if (s$preset == "half wrong") {
    flip <- c(sample(which(picked), 2), sample(which(!picked), 2))
    label[flip] <- !label[flip]
  }
  fixed <- best_cut(s$shape, s$sep, scale, if (s$rule == "mixed") "best sum" else s$rule)
  rule <- study_rules(s$rule, K)
  assumed <- study_rules(s$assumed_rule, K)
  rows <- list()
  z <- lapply(seq_len(K), function(i) {
    pre <- if (picked[i]) NULL else fixed
    if (s$scale == "continuous") {
      r <- draw_smooth(n1[i], n0[i], d[i], rule[i], pre)
      ks <- NULL
    } else {
      r <- draw_whole(1, n1[i], n0[i], curves(s$shape, d[i], scale), rule[i], pre)
      r$cut <- scale$edges[r$k]
      ks <- intersect(r$k + seq(-s$printed, s$printed), seq_along(scale$edges))
    }
    cuts <- if (is.null(ks)) r$cut else scale$edges[ks]
    fn <- if (is.null(ks)) n1[i] - r$tp else n1[i] - r$all_tp[1, ks]
    tn <- if (is.null(ks)) r$tn else n0[i] - r$all_fp[1, ks]
    rows[[i]] <<- data.frame(
      study = i, g = rep(c("case", "well"), each = length(cuts)), cut = rep(cuts, 2),
      x = c(fn, tn), n = rep(c(n1[i], n0[i]), each = length(cuts))
    )
    c(tp = r$tp, tn = r$tn, true_se = r$true_se, true_sp = r$true_sp, cut = r$cut)
  })
  z <- as.data.frame(do.call(rbind, z))
  se <- z$tp / n1
  sp <- z$tn / n0
  e <- excess(se, sp, label, tabs[table_key(n1, n0, s, assumed)])
  cse <- se - e[, 1]
  csp <- sp - e[, 2]
  w1 <- pooled_weights(cse, n1)
  w0 <- pooled_weights(csp, n0)
  none <- matrix(NA_real_, 2, 3)
  try_fit <- function(x) if (rivals) tryCatch(x, error = function(err) none) else none
  pre <- !label
  est <- list(
    new = rbind(t_pool(cse), t_pool(csp)),
    "new, noise range" = noise_range(cse, csp, n1, n0, label, tabs[table_key(n1, n0, s, assumed)]),
    "new, pooled weights" = rbind(t_pool(cse, w1), t_pool(csp, w0)),
    "new, usual weights" = rbind(usual_weights(cse, se, n1), usual_weights(csp, sp, n0)),
    "equal weights, no correction" = rbind(t_pool(se), t_pool(sp)),
    bivariate = try_fit(bivariate(z$tp, n1, z$tn, n0)),
    "preset only" = if (sum(pre) >= 3) try_fit(bivariate(z$tp[pre], n1[pre], z$tn[pre], n0[pre])) else none,
    "summary curve 2010" = try_fit(ruecker(z$tp, n1, z$tn, n0)),
    "threshold model" = try_fit(threshold_model(do.call(rbind, rows), z$cut)),
    "threshold model, separate" = if (s$printed > 0) try_fit(threshold_model(do.call(rbind, rows), z$cut, "(0 + case + well | study)")) else none
  )
  target <- c(mean(z$true_se), mean(z$true_sp))
  f <- if (s$scale == "continuous") list(F1 = pnorm(fixed - s$sep), F0 = pnorm(fixed)) else lapply(curves(s$shape, s$sep, scale), `[`, fixed)
  own <- rbind(c(weighted.mean(z$true_se, w1), weighted.mean(z$true_sp, w0)))
  out <- do.call(rbind, lapply(names(est), function(m) {
    data.frame(
      method = m, part = c("sensitivity", "specificity"), est = est[[m]][, 1], lo = est[[m]][, 2], hi = est[[m]][, 3],
      target = target, best = c(1 - f$F1, f$F0),
      own = if (m == "new, pooled weights") own[1, ] else if (m == "preset only" && any(pre)) c(mean(z$true_se[pre]), mean(z$true_sp[pre])) else target
    )
  }))
  out
}
