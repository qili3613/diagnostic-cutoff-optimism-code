code <- here::here("sim")
source(file.path(code, "core.R"))
x <- read.csv(here::here("example-crp", "crp.csv"))
ok <- function(a, what) cat(if (all(a)) "pass" else "FAIL", what, if (!all(a)) x$study[!a], "\n")
n1 <- x$tp + x$fn
n0 <- x$tn + x$fp
ok(abs(x$tp / n1 - x$se_printed) <= 0.0051, "sensitivity matches the printed value")
ok(abs(x$tn / n0 - x$sp_printed) <= 0.0051, "specificity matches the printed value")
ok(n1 == x$sick_table1, "number sick matches Table 1")
ok(n1 + n0 == x$total_table1, "study size matches Table 1")
cat(if (sum(n1 + n0) == 1404) "pass" else "FAIL", "total", sum(n1 + n0), "printed 1404\n")
z <- x[x$cutoff == 20, ]
r <- round(100 * bivariate(z$tp, z$tp + z$fn, z$tn, z$tn + z$fp), 1)
cat("cutoff of 20 mg/L,", nrow(z), "studies,", sum(z$tp + z$fn + z$tn + z$fp), "women\n")
cat("sensitivity ours", r[1, ], "printed 59 (47.7 to 69.0)\nspecificity ours", r[2, ], "printed 83 (74.0 to 89.2)\n")
cat("own cutoff,", sum(x$own_cutoff == "yes"), "studies, median sick", median(n1[x$own_cutoff == "yes"]), "well", median(n0[x$own_cutoff == "yes"]), "\n")
