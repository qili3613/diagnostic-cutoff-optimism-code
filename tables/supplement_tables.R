folder <- function(...) here::here(...)
r1 <- function(x) {
  v <- sprintf("%.1f", floor(abs(x) * 10 + 0.5 + 1e-7) / 10)
  ifelse(is.na(x), "–", ifelse(x < 0 & v != "0.0", paste0("−", v), v))
}
write_table <- function(name, head, rows, align) {
  line <- function(x) paste0("| ", paste(x, collapse = " | "), " |")
  writeLines(c(line(head), paste0("|", paste(align, collapse = "|"), "|"), vapply(rows, line, "")), folder("tables", paste0(name, ".md")))
}
source(folder("sim", "settings.R"))
labels <- c(
  "Base case", "5 studies", "10 studies", "30 studies", "8 to 12 with disease", "Large studies", "Low prevalence",
  "Very mixed sizes", "Weak test", "Strong test", "No heterogeneity", "Wide heterogeneity", "Score 0 to 12",
  "Continuous score", "Corner rule", "Sensitivity 90% rule", "Half preset", "Large studies preset", "Five cutoffs reported",
  "Wrong scale", "Skewed scores", "Unequal variances", "Bimodal scores", "Corner rule, unknown", "Sensitivity 90%, unknown", "Four mislabelled"
)
names(labels) <- names(settings)
parts <- c("sensitivity", "specificity")
summary_of <- function(where, expected = names(settings)) {
  x <- do.call(rbind, lapply(list.files(folder("sim", where), "^setting_.*rds$", full.names = TRUE), readRDS))
  stopifnot(setequal(x$setting, expected))
  do.call(rbind, lapply(split(x, list(x$setting, x$method, x$part), drop = TRUE), function(q) {
    q <- q[!is.na(q$est), ]
    if (nrow(q) == 0) return(NULL)
    cover <- function(t) if (is.na(q$lo[1])) NA else 100 * mean(q$lo <= t & t <= q$hi)
    data.frame(
      setting = q$setting[1], method = q$method[1], part = q$part[1],
      off = 100 * mean(q$est - q$target), rmse = 100 * sqrt(mean((q$est - q$target)^2)),
      coverage = cover(q$target), width = 100 * mean(q$hi - q$lo),
      rmse_own = 100 * sqrt(mean((q$est - q$own)^2)), coverage_own = cover(q$own)
    )
  }))
}
value <- function(s, setting, method, part, what) {
  v <- s[[what]][s$setting == setting & s$method == method & s$part == part]
  if (length(v) == 0) NA else v
}
grouped <- function(cells, n) {
  g <- vapply(settings, `[[`, "", "group")
  c(
    list(c("**Assumptions hold**", rep("", n))), lapply(names(settings)[g == "fits"], function(k) c(labels[[k]], cells(k))),
    list(c("**Assumptions broken**", rep("", n))), lapply(names(settings)[g == "broken"], function(k) c(labels[[k]], cells(k)))
  )
}
by_part <- function(x) paste0(rep(c("Sensitivity» ", "Specificity» "), each = length(x)), rep(x, 2))

s <- summary_of("main")
measure <- function(name, what, methods) {
  cells <- function(k) r1(unlist(lapply(parts, function(p) vapply(methods, function(m) value(s, k, m, p, what), 0))))
  write_table(name, c("Setting", by_part(names(methods))), grouped(cells, 2 * length(methods)), c(":--", rep("--:", 2 * length(methods))))
}
point <- c("Corr." = "new, noise range", "Uncorr." = "equal weights, no correction", "Bivar." = "bivariate", "Thresh." = "threshold model", "Curve" = "summary curve 2010")
range <- c("Model" = "new, noise range", "*t*" = "new", "Uncorr." = "equal weights, no correction", "Bivar." = "bivariate", "Thresh." = "threshold model")
measure("error", "off", point)
measure("rmse", "rmse", point)
measure("coverage", "coverage", range)
measure("width", "width", range)

w <- c("Usual" = "new, usual weights", "Pooled" = "new, pooled weights")
cells <- function(k) r1(unlist(lapply(parts, function(p) c(vapply(w, function(m) value(s, k, m, p, "off"), 0), vapply(w, function(m) value(s, k, m, p, "coverage"), 0)))))
write_table("weights", c("Setting", by_part(c("Usual error", "Pooled error", "Usual coverage", "Pooled coverage"))), grouped(cells, 8), c(":--", rep("--:", 8)))

rows <- unlist(lapply(c("half preset", "big studies preset", "half preset, four mislabelled"), function(k) {
  lapply(parts, function(p) c(
    labels[[k]], tools::toTitleCase(p),
    r1(c(value(s, k, "new, noise range", p, "rmse"), value(s, k, "new, noise range", p, "coverage"))),
    r1(vapply(c("rmse", "coverage", "rmse_own", "coverage_own"), function(v) value(s, k, "preset only", p, v), 0))
  ))
}), recursive = FALSE)
write_table("preset", c("Setting", "Measure", "Corrected» RMSE", "Corrected» Coverage", "Preset only, all studies» RMSE", "Preset only, all studies» Coverage", "Preset only, preset studies» RMSE", "Preset only, preset studies» Coverage"), rows, c(":--", ":--", rep("--:", 6)))

detail <- function(s, k, name, methods) lapply(names(methods), function(m) c(
  name, m, r1(unlist(lapply(parts, function(p) vapply(c("off", "rmse", "coverage", "width"), function(v) value(s, k, methods[[m]], p, v), 0))))
))
head <- c("Method", by_part(c("Error", "RMSE", "Coverage", "Width")))
versions <- c("Corrected, model-based" = "new, noise range", "Threshold, shared effect" = "threshold model", "Threshold, separate effects" = "threshold model, separate")
write_table("five", head, lapply(detail(s, "five cutoffs printed", "", versions), `[`, -1), c(":--", rep("--:", 8)))

mixed <- summary_of("mixed", names(mixed_settings))
versions <- c("Corrected, model-based" = "new, noise range", "Corrected, *t*" = "new", "Uncorrected" = "equal weights, no correction", "Bivariate model" = "bivariate", "Threshold model" = "threshold model", "Summary curve" = "summary curve 2010")
rows <- unlist(Map(function(k, title) c(list(c(title, rep("", 8))), lapply(detail(mixed, k, "", versions), `[`, -1)), names(mixed_settings), c("**Rules known**", "**Rules not known**")), recursive = FALSE)
write_table("mixed", head, rows, c(":--", rep("--:", 8)))

review <- summary_of("review", names(review_settings))
rows <- unlist(Map(function(k, title) c(list(c(title, rep("", 8))), lapply(detail(review, k, "", versions), `[`, -1)), names(review_settings), c("**Flat peak**", "**Sharp peak**", "**Small studies better**", "**Small studies worse**")), recursive = FALSE)
write_table("review", head, rows, c(":--", rep("--:", 8)))

healthy <- summary_of("healthy", names(healthy_settings))
rows <- unlist(Map(function(k, title) c(list(c(title, rep("", 8))), lapply(detail(healthy, k, "", versions), `[`, -1)), names(healthy_settings), c("**Lower scores, mean 3 and standard deviation 3**", "**Higher scores, mean 7 and standard deviation 5**")), recursive = FALSE)
write_table("healthy", head, rows, c(":--", rep("--:", 8)))

z <- summary_of("range_test")
m <- c("new", "new, noise range")
cells <- function(k) r1(unlist(lapply(parts, function(p) c(vapply(m, function(j) value(z, k, j, p, "coverage"), 0), vapply(m, function(j) value(z, k, j, p, "width"), 0)))))
write_table("range", c("Setting", by_part(c("*t* coverage", "Model coverage", "*t* width", "Model width"))), grouped(cells, 8), c(":--", rep("--:", 8)))
limit <- ifelse(vapply(settings, `[[`, "", "group")[z$setting] == "fits", 90, 85)
for (j in m) {
  i <- z$method == j
  cat(j, "meets", sum(z$coverage[i] >= limit[i]), "above 98", sum(z$coverage[i] > 98), "lowest", tapply(z$coverage[i], limit[i], min), "\n")
}
cat("largest error of the corrected estimate with the usual weights", max(s$off[s$method == w[1]]), "\n")

q <- read.csv(folder("example-phq9", "scores.csv"))
half <- 14
write_table("scores", rep(c("Score", "With", "Without"), 2), lapply(1:half, function(i) unlist(lapply(c(i, i + half), function(j) c(q$score[j], format(q$sick[j], big.mark = ",", trim = TRUE), format(q$well[j], big.mark = ",", trim = TRUE))))), rep("--:", 6))

x <- read.csv(folder("example-crp", "crp.csv"))
out <- readLines(folder("example-crp", "results.txt"))
out <- out[(grep("sum_above_chance", out) + 1):length(out)]
e <- read.table(text = out[grepl("[0-9]{4} +-?[0-9.]+ +[0-9.]+ +[0-9.]+ +[0-9.]+$", out)], col.names = c("name", "year", "sum", "se", "sp", "chance"))
e$study <- paste(e$name, e$year)
stopifnot(setequal(e$study, x$study[x$own_cutoff == "yes"]))
i <- match(x$study, e$study)
show <- function(v, f) ifelse(is.na(i), "–", f(v[i]))
rows <- lapply(seq_len(nrow(x)), function(j) c(
  x$study[j], x$tp[j], x$fn[j], x$tn[j], x$fp[j], if (is.na(i[j])) "Preset" else "Selected",
  show(e$se, r1)[j], show(e$sp, r1)[j], show(e$chance, function(v) ifelse(v < 0.001, "<0.1", r1(100 * v)))[j]
))
write_table("crp", c("Study", "TP", "FN", "TN", "FP", "Cutoff", "Correction» Sensitivity", "Correction» Specificity", "Chance (%)"), rows, c(":--", rep("--:", 4), ":--", rep("--:", 3)))
