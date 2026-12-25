library(parallel)
source(here::here("sim", "core.R"))
x <- read.csv(here::here("example-crp", "crp.csv"))
n1 <- x$tp + x$fn
n0 <- x$tn + x$fp
own <- which(x$own_cutoff == "yes")
n <- c(100, 134, 194, 386, 500)
job <- rbind(
  data.frame(seed = 8450 + seq_along(n), n1 = round(n / 10), n0 = n - round(n / 10), scale = "0-27", rule = "best sum", M = 20000),
  do.call(rbind, lapply(c("best sum", "corner", "sens 90"), function(rule) {
    i <- if (rule == "best sum") seq_len(nrow(x)) else own
    data.frame(seed = 8300 + i, n1 = n1[i], n0 = n0[i], scale = "continuous", rule = rule, M = ifelse(n1 + n0 > 200, 2000, 8000)[i])
  }))
)
cl <- makeCluster(detectCores())
invisible(clusterCall(cl, function(f) source(f), here::here("sim", "core.R")))
tabs <- parLapplyLB(cl, seq_len(nrow(job)), function(i, job) {
  set.seed(job$seed[i])
  with(job[i, ], excess_table(n1, n0, scale, rule, M))
}, job, chunk.size = 1)
stopCluster(cl)
r <- vapply(tabs, slope_range, c(0, 0))
cat(sprintf("%s: %d tables, J rises throughout in %d, slopes from %.2f to %.2f\n", c("PHQ-9", "CRP"),
  tapply(job$seed, job$scale, length), tapply(vapply(tabs, function(q) all(rising(q)), NA), job$scale, sum),
  tapply(r[1, ], job$scale, min), tapply(r[2, ], job$scale, max)), sep = "")

q <- tabs[[1]]
q[8, 3] <- q[7, 3]
J <- q[7, 3] + c(-1e-9, 0, 1e-9)
cat("jump in d at a repeated value of J:", signif(diff(range(d_at(q, J))), 2), "\n")
