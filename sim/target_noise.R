source(here::here("sim", "core.R"))
source(here::here("sim", "settings.R"))
ratio <- function(size, scale_name, d, M = 6000) {
  scale <- scales[[scale_name]]
  g <- expand.grid(sizes[[size]])
  slope <- c(0, 0)
  kept <- list()
  for (i in seq_len(nrow(g))) {
    r <- lapply(c(d - 0.2, d, d + 0.2), function(u) {
      z <- draw_whole(M, g$n1[i], g$n0[i], curves("bell", u, scale), "best sum")
      list(D = cbind(z$tp / g$n1[i] - z$true_se, z$tn / g$n0[i] - z$true_sp), J = z$true_se + z$true_sp - 1)
    })
    m <- vapply(r, function(a) c(colMeans(a$D), mean(a$J)), numeric(3))
    slope <- slope + (m[1:2, 3] - m[1:2, 1]) / (m[3, 3] - m[3, 1]) / nrow(g)
    kept[[i]] <- r[[2]]
  }
  A <- diag(2) - outer(slope, c(1, 1)) / (1 + sum(slope))
  V <- Reduce(`+`, lapply(kept, function(e) var(e$D)))
  full <- Reduce(`+`, lapply(kept, function(e) var(e$D - outer(e$J, slope))))
  out <- sqrt(diag(A %*% full %*% t(A)) / diag(A %*% V %*% t(A)))
  cat(sprintf("%-10s %-12s d %.1f  slopes %6.3f %6.3f  ratio of standard errors %.3f %.3f\n", size, scale_name, d, slope[1], slope[2], out[1], out[2]))
}
set.seed(2611)
for (d in c(1, 1.6, 2.2)) ratio("mixed", "0-27", d)
ratio("few cases", "0-27", 1.6)
ratio("large", "0-27", 1.6)
ratio("mixed", "0-12", 1.6)
