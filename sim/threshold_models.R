library(parallel)
code <- here::here("sim")
load_code <- function(code) for (f in c("core.R", "settings.R", "one_review.R")) source(file.path(code, f))
load_code(code)
forms <- c(
  "one intercept" = "(1 | study)",
  "separate intercepts" = "(0 + case + well | study)",
  "one intercept, one slope" = "(1 + cut | study)"
)
cl <- makeCluster(8)
invisible(clusterCall(cl, load_code, code))
for (name in c("base", "five cutoffs printed")) {
  s <- settings[[name]]
  need <- tables_needed(list(s))
  blank <- setNames(rep(list(excess_table(10, 50, s$assumed_scale, "best sum", 50)), nrow(need)), need$key)
  got <- do.call(rbind, parLapply(cl, 1:400, function(r, s, blank, forms) {
    set.seed(9e6 + r)
    kept <- NULL
    fit <- threshold_model
    threshold_model <<- function(rows, used) {
      kept <<- list(rows, used)
      matrix(NA_real_, 2, 3)
    }
    z <- one_review(s, blank)
    threshold_model <<- fit
    target <- z$target[z$method == "new"]
    do.call(rbind, lapply(names(forms), function(f) {
      m <- tryCatch(fit(kept[[1]], kept[[2]], forms[[f]]), error = function(e) matrix(NA, 2, 3))
      data.frame(form = f, part = c("sensitivity", "specificity"), off = 100 * (m[, 1] - target), hold = m[, 2] <= target & target <= m[, 3])
    }))
  }, s, blank, forms))
  cat("\n", name, "\n", sep = "")
  out <- do.call(rbind, lapply(split(got, list(got$form, got$part)), function(q) data.frame(
    form = q$form[1], part = q$part[1], failed = sum(is.na(q$off)), off = round(mean(q$off, na.rm = TRUE), 2),
    error = round(sqrt(mean(q$off^2, na.rm = TRUE)), 2), coverage = round(100 * mean(q$hold, na.rm = TRUE), 1)
  )))
  print(out, row.names = FALSE)
}
stopCluster(cl)
