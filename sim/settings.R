sizes <- list(
  mixed = list(n1 = c(10, 15, 25, 40, 65, 100), n0 = c(50, 90, 160, 300)),
  "few cases" = list(n1 = c(8, 10, 12), n0 = c(60, 90, 120)),
  large = list(n1 = c(100, 150, 200), n0 = c(300, 600, 900)),
  "few sick" = list(n1 = c(8, 12, 16, 20), n0 = c(100, 200, 300)),
  "very mixed" = list(n1 = c(10, 20, 50, 100, 200), n0 = c(90, 180, 450, 900))
)

setting <- function(label, group = "fits", K = 15, size = "mixed", sep = 1.6, spread = 0.3,
                    scale = "0-27", assumed_scale = scale, shape = "bell", rule = "best sum",
                    assumed_rule = rule, preset = "none", printed = 0, link = 0) {
  as.list(environment())
}

settings <- list(
  setting("base"),
  setting("5 studies", K = 5),
  setting("10 studies", K = 10),
  setting("30 studies", K = 30),
  setting("few cases", size = "few cases"),
  setting("large studies", size = "large"),
  setting("few sick, many well", size = "few sick"),
  setting("very mixed sizes", size = "very mixed"),
  setting("weak test", sep = 1.0),
  setting("strong test", sep = 2.2),
  setting("no spread", spread = 0),
  setting("wide spread", spread = 0.6),
  setting("score 0 to 12", scale = "0-12"),
  setting("continuous score", scale = "continuous"),
  setting("corner rule, known", rule = "corner"),
  setting("sensitivity 90% rule, known", rule = "sens 90"),
  setting("half preset", preset = "half"),
  setting("big studies preset", preset = "big"),
  setting("five cutoffs printed", printed = 2),
  setting("continuous, scale assumed wrongly", "broken", scale = "continuous", assumed_scale = "0-27"),
  setting("skewed curves", "broken", shape = "skewed"),
  setting("unequal spread of scores", "broken", shape = "unequal"),
  setting("two humps", "broken", shape = "humped"),
  setting("corner rule, not known", "broken", rule = "corner", assumed_rule = "best sum"),
  setting("sensitivity 90% rule, not known", "broken", rule = "sens 90", assumed_rule = "best sum"),
  setting("half preset, four mislabelled", "broken", preset = "half wrong")
)
names(settings) <- vapply(settings, `[[`, "", "label")

mixed_settings <- list(
  setting("mixed rules, known", rule = "mixed"),
  setting("mixed rules, not known", "broken", rule = "mixed", assumed_rule = "best sum")
)
review_settings <- list(
  setting("flat peak", "broken", shape = "flat"),
  setting("sharp peak", "broken", shape = "sharp"),
  setting("small studies better", link = -0.8),
  setting("small studies worse", link = 0.8)
)
healthy_settings <- list(
  setting("lower healthy scores", "broken", scale = "0-27, lower scores", assumed_scale = "0-27"),
  setting("higher healthy scores", "broken", scale = "0-27, higher scores", assumed_scale = "0-27")
)
names(healthy_settings) <- vapply(healthy_settings, `[[`, "", "label")
names(review_settings) <- vapply(review_settings, `[[`, "", "label")

names(mixed_settings) <- vapply(mixed_settings, `[[`, "", "label")

study_rules <- function(rule, K) rep_len(if (rule == "mixed") c("best sum", "corner", "sens 90") else rule, K)

table_key <- function(n1, n0, s, rule = s$assumed_rule) paste(n1, n0, s$assumed_scale, rule, sep = "|")

tables_needed <- function(set) {
  x <- do.call(rbind, lapply(set, function(s) {
    z <- expand.grid(n1 = sizes[[s$size]]$n1, n0 = sizes[[s$size]]$n0, rule = unique(study_rules(s$assumed_rule, 3)), stringsAsFactors = FALSE)
    data.frame(n1 = z$n1, n0 = z$n0, scale = s$assumed_scale, rule = z$rule, key = table_key(z$n1, z$n0, s, z$rule))
  }))
  x[!duplicated(x$key), ]
}
