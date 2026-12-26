code <- here::here("sim")
source(file.path(code, "core.R"))
x <- read.csv(here::here("example-crp", "crp.csv"))
n1 <- x$tp + x$fn
n0 <- x$tn + x$fp
se <- x$tp / n1
sp <- x$tn / n0
own <- x$own_cutoff == "yes"
workers <- min(9, parallel::detectCores())

tables <- function(rule, who) {
  out <- vector("list", nrow(x))
  M <- ifelse(n1 + n0 > 200, 2000, 8000)
  out[who] <- parallel::parLapplyLB(cl, which(who), function(i, n1, n0, rule, M) {
    set.seed(8300 + i)
    excess_table(n1[i], n0[i], "continuous", rule, M[i])
  }, n1, n0, rule, M, chunk.size = 1)
  out
}
line <- function(name, r) cat(sprintf(
  "%-44s %5.1f (%5.1f to %5.1f)   %5.1f (%5.1f to %5.1f)\n",
  name, 100 * r[1, 1], 100 * r[1, 2], 100 * r[1, 3], 100 * r[2, 1], 100 * r[2, 2], 100 * r[2, 3]
))
new <- function(name, tabs, who, t = FALSE) {
  e <- excess(se, sp, who, ifelse(who, tabs, tabs[which(who)[1]]))
  line(name, noise_range(se - e[, 1], sp - e[, 2], n1, n0, who, tabs))
  if (t) line("  same with the t interval", rbind(t_pool(se - e[, 1]), t_pool(sp - e[, 2])))
  invisible(e)
}
cl <- parallel::makeCluster(workers)
invisible(parallel::clusterCall(cl, function(f) source(f), file.path(code, "core.R")))
best <- tables("best sum", rep(TRUE, nrow(x)))
corner <- tables("corner", own)
high <- own & se >= 0.9
sens <- best
sens[high] <- tables("sens 90", high)[high]
parallel::stopCluster(cl)

cat("Percent, with 95% range\n", sprintf("%-44s %-24s   %s", "", "sensitivity", "specificity"), "\n", sep = "")
e <- new("New method, main analysis", best, own, TRUE)
line("Equal weights, no correction", rbind(t_pool(se), t_pool(sp)))
line("Bivariate model, all 17", bivariate(x$tp, n1, x$tn, n0))
line("Bivariate model, nine preset", with(x[!own, ], bivariate(tp, tp + fn, tn, tn + fp)))
line("Summary curve 2010", ruecker(x$tp, n1, x$tn, n0))
new("1 Nearest the corner", corner, own)
new(sprintf("2 Sensitivity at least 90%% in %d, Youden rest", sum(high)), sens, own)
new(sprintf("3 All with J of at least 0 picked, %d", sum(se + sp >= 1)), best, se + sp >= 1)

cat("\nCorrection in each study, points, and the chance of a sum this low under the rule\n")
J <- mean(se + sp - 1 - rowSums(e))
set.seed(8350)
chance <- vapply(which(own), function(i) {
  q <- best[[i]]
  d <- d_at(q, J)
  mean(replicate(4000, {
    z <- draw_smooth(n1[i], n0[i], d, "best sum")
    z$tp / n1[i] + z$tn / n0[i]
  }) <= se[i] + sp[i] + 1e-9)
}, 0)
print(data.frame(study = x$study[own], sum_above_chance = round(se + sp - 1, 3)[own], se = round(100 * e[own, 1], 1), sp = round(100 * e[own, 2], 1), chance = round(chance, 4)), row.names = FALSE)
bad <- which(own)[chance < 0.01]
if (length(bad)) {
  keep <- own
  keep[bad] <- FALSE
  new("\n4 Studies that fail the check as preset", best, keep)
}
