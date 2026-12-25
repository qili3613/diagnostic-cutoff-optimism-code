code <- here::here("sim")
for (f in c("core.R", "settings.R", "one_review.R")) source(file.path(code, f))
set.seed(8200)
say <- function(ok, ...) cat(if (ok) "pass" else "FAIL", " ", sprintf(...), "\n", sep = "")

n1 <- 25
z <- replicate(20000, unlist(draw_smooth(n1, 90, 1.6, "sens 90")[1:4]))
got <- cbind(z[1, ] / n1 - z[3, ], z[2, ] / 90 - z[4, ])
slow <- t(replicate(20000, {
  x <- rnorm(n1, 1.6)
  w <- rnorm(90)
  v <- sort(c(x, w))
  cuts <- (v[-1] + v[-length(v)]) / 2
  cut <- max(cuts[vapply(cuts, function(q) mean(x > q) >= 0.9, NA)])
  at <- max(x[vapply(x, function(q) mean(x >= q) >= 0.9, NA)])
  c(mean(x > cut) - pnorm(1.6 - cut), mean(w <= cut) - pnorm(cut), mean(x >= at) - pnorm(1.6 - at))
}))
k <- ceiling(0.9 * n1)
say(abs(mean(slow[, 3]) - k / (n1 * (n1 + 1))) < 4 * sd(slow[, 3]) / sqrt(20000), "sensitivity rule on the score, excess %.5f, exact %.5f", mean(slow[, 3]), k / (n1 * (n1 + 1)))
gap <- colMeans(got) - colMeans(slow[, 1:2])
say(all(abs(gap) < 4 * apply(got, 2, sd) * sqrt(2 / 20000)), "sensitivity rule halfway, gaps to the direct search %.5f and %.5f", gap[1], gap[2])

z <- replicate(3000, unlist(draw_smooth(1000, 9000, 1.6, "best sum")[1:4]))
e <- c(mean(z[1, ] / 1000 - z[3, ]), mean(z[2, ] / 9000 - z[4, ]))
f <- dnorm(0.8)
rule <- 1.328257 * (f * (1 / 1000 + 1 / 9000))^(2 / 3) * (1.6 * f)^(-1 / 3)
say(abs(e[1] / sum(e) - 0.9) < 0.03, "split %.3f, formula 0.900", e[1] / sum(e))
say(abs(sum(e) / rule - 1) < 0.10, "size %.5f, formula %.5f", sum(e), rule)

f0 <- curves("bell", 1.6, scales[["0-27"]])
a <- draw_whole(40000, 25, 90, f0, "best sum")
b <- t(replicate(8000, {
  x <- round(rnorm(25, 5 + 4 * 1.6, 4)); w <- round(rnorm(90, 5, 4))
  s <- vapply(1:27, function(c) mean(x >= c), 0); q <- vapply(1:27, function(c) mean(w < c), 0)
  k <- pick(t(s), t(q), "best sum")
  c(s[k] - 1 + f0$F1[k], q[k] - f0$F0[k])
}))
d <- c(mean(a$tp / 25 - a$true_se), mean(a$tn / 90 - a$true_sp)) - colMeans(b)
say(all(abs(d) < 4 * apply(b, 2, sd) / sqrt(8000) * 1.2), "raw scores against counts, gaps %.5f and %.5f", d[1], d[2])

q <- optimize(function(q) plogis(1 + 1.4 * qlogis(q)) - q, c(0.001, 0.999), maximum = TRUE, tol = 1e-9)$maximum
best <- c(plogis(1 + 1.4 * qlogis(q)), 1 - q)
r <- ruecker(1e6 * rep(best[1], 4), rep(1e6, 4), 1e6 * rep(best[2], 4), rep(1e6, 4))
say(all(abs(r[, 1] - best) < 0.002), "summary curve %.4f and %.4f, exact %.4f and %.4f", r[1, 1], r[2, 1], best[1], best[2])

s <- setting("t", preset = "half")
n1b <- rep(20000, 15); n0b <- rep(40000, 15)
d15 <- rnorm(15, 1.6, 0.3)
c15 <- rep(8:12, 3)
sc <- scales[["0-27"]]
F1 <- vapply(1:15, function(i) curves("bell", d15[i], sc)$F1[c15[i]], 0)
F0 <- curves("bell", 1.6, sc)$F0[c15]
b <- bivariate(rbinom(15, n1b, 1 - F1), n1b, rbinom(15, n0b, F0), n0b)
truth <- c(mean(1 - F1), mean(F0))
mid <- c(plogis(mean(qlogis(1 - F1))), plogis(mean(qlogis(F0))))
say(all(abs(b[, 1] - mid) < 0.005), "bivariate %.4f and %.4f, middle study %.4f and %.4f, plain average %.4f and %.4f", b[1, 1], b[2, 1], mid[1], mid[2], truth[1], truth[2])
rows <- do.call(rbind, lapply(1:15, function(i) data.frame(
  study = i, g = c("case", "well"), cut = sc$edges[c15[i]],
  x = c(rbinom(1, 20000, F1[i]), rbinom(1, 40000, F0[i])), n = c(20000, 40000)
)))
m <- threshold_model(rows, sc$edges[c15])
say(all(is.finite(m)) && all(abs(m[, 1] - truth) < 0.03), "threshold model %.3f and %.3f, truth %.3f and %.3f", m[1, 1], m[2, 1], truth[1], truth[2])

say(all(excess(c(.8, .7), c(.9, .8), c(FALSE, FALSE), NULL) == 0), "no picking, no correction")

r <- noise_range(c(.8, .7, .75), c(.9, .8, .85), c(20, 30, 40), c(90, 90, 90), rep(FALSE, 3), NULL)
w <- 1.959964 * c(sqrt(.75 * .25 * (1 / 20 + 1 / 30 + 1 / 40)), sqrt(.85 * .15 * 3 / 90)) / 3
say(all(abs(r[, 3] - r[, 1] - w) < 1e-6), "noise range at preset cutoffs, half widths %.4f and %.4f, exact %.4f and %.4f", r[1, 3] - r[1, 1], r[2, 3] - r[2, 1], w[1], w[2])

s <- setting("t", spread = 0)
sizes$one <- list(n1 = c(30, 30), n0 = c(120, 120))
s$size <- "one"
q <- list(excess_table(30, 120, "0-27", "best sum", 20000))
names(q) <- "30|120|0-27|best sum"
z <- do.call(rbind, lapply(1:3000, function(i) one_review(s, q, rivals = FALSE)))
z <- z[z$method == "new, noise range", ]
seen <- tapply(z$est - z$target, z$part, sd)
said <- tapply((z$hi - z$lo) / 2 / qnorm(0.975), z$part, mean)
say(all(abs(said / seen - 1) < 0.10), "standard errors from the tables %.4f and %.4f, seen %.4f and %.4f", said[1], said[2], seen[1], seen[2])
