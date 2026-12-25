arg <- commandArgs(TRUE)
code <- here::here("sim")
source(file.path(code, "settings.R"))
settings <- c(settings, mixed_settings, review_settings, healthy_settings)
folder <- file.path(code, if (length(arg) > 0) arg[1] else "trial")
x <- do.call(rbind, lapply(list.files(folder, "^setting_.*rds$", full.names = TRUE), readRDS))
x$group <- vapply(settings[x$setting], `[[`, "", "group")

one <- function(q) {
  ok <- !is.na(q$est)
  p <- q[ok, ]
  cover <- function(truth) if (all(is.na(p$lo))) NA else 100 * mean(p$lo <= truth & truth <= p$hi)
  data.frame(
    setting = q$setting[1], group = q$group[1], method = q$method[1], part = q$part[1], repeats = nrow(q), failed = sum(!ok),
    off = 100 * mean(p$est - p$target), error = 100 * sqrt(mean((p$est - p$target)^2)),
    coverage = cover(p$target), width = 100 * mean(p$hi - p$lo),
    error_own = 100 * sqrt(mean((p$est - p$own)^2)), coverage_own = cover(p$own),
    off_best = 100 * mean(p$est - p$best), coverage_best = cover(p$best)
  )
}
s <- do.call(rbind, lapply(split(x, list(x$setting, x$method, x$part), drop = TRUE), function(q) if (all(is.na(q$est))) NULL else one(q)))
s <- s[order(match(s$setting, names(settings)), s$part, s$method), ]
num <- vapply(s, is.double, TRUE)
s[num] <- lapply(s[num], round, 2)
write.csv(s, file.path(folder, "summary.csv"), row.names = FALSE)

both <- s[s$method %in% c("new", "new, noise range"), ]
limit <- ifelse(both$group == "fits", 90, 85)
marks <- data.frame(both[c("setting", "group", "part", "method", "off", "error", "coverage", "width")], limit, met = both$coverage >= limit, too_wide = both$coverage > 98)
write.csv(marks, file.path(folder, "marks.csv"), row.names = FALSE)
print(marks, row.names = FALSE)

a <- s[s$method == "new", ]
error_of <- function(m) s$error[s$method == m][match(paste(a$setting, a$part), paste(s$setting, s$part)[s$method == m])]
cat(sprintf(
  "\nSmaller error than equal weights with no correction in %.0f%% of rows, mark 80%%\n",
  100 * mean(a$error < error_of("equal weights, no correction"))
))
h <- a$setting == "half preset"
if (any(h)) cat("Smaller error than preset only when half are preset, sensitivity and specificity:", (a$error < error_of("preset only"))[h], "\n")
