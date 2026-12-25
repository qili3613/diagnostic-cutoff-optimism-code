arg <- commandArgs(TRUE)
code <- here::here("sim")
source(file.path(code, "settings.R"))
folder <- file.path(code, if (length(arg) > 0) arg[1] else "range_test")
out <- do.call(rbind, lapply(list.files(folder, "^setting_.*rds$", full.names = TRUE), function(f) {
  x <- readRDS(f)
  do.call(rbind, lapply(c("sensitivity", "specificity"), function(p) {
    g <- function(m) x[x$method == m & x$part == p, ]
    a <- g("new")
    b <- g("new, noise range")
    stopifnot(all.equal(a$est, b$est))
    hold <- function(q) floor(1000 * mean(q$lo <= q$target & q$target <= q$hi) + 0.5 + 1e-7) / 10
    data.frame(
      setting = a$setting[1], part = p, mark = if (settings[[a$setting[1]]]$group == "fits") 90 else 85,
      off = round(100 * mean(a$est - a$target), 2), t = hold(a), noise = hold(b),
      t_width = round(100 * mean(a$hi - a$lo), 1), noise_width = round(100 * mean(b$hi - b$lo), 1)
    )
  }))
}))
print(out, row.names = FALSE)
cat(sprintf(
  "\nRows of %d that meet the mark. t %d, noise range %d. Above 98%%. t %d, noise range %d\n",
  nrow(out), sum(out$t >= out$mark), sum(out$noise >= out$mark), sum(out$t > 98), sum(out$noise > 98)
))
