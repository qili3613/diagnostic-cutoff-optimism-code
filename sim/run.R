library(parallel)
code <- here::here("sim")
arg <- commandArgs(TRUE)
reps <- if (length(arg) > 0) as.integer(arg[1]) else 20L
from <- if (length(arg) > 1) as.integer(arg[2]) else 1L
to <- if (length(arg) > 2) as.integer(arg[3]) else Inf
out <- here::here("sim", if (length(arg) > 3) arg[4] else "trial")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1, OMP_NUM_THREADS = 1)

load_code <- function(code) for (f in c("core.R", "settings.R", "one_review.R")) source(file.path(code, f))
load_code(code)
all_settings <- c(settings, mixed_settings, review_settings, healthy_settings)
use <- seq(from, if (is.finite(to)) to else length(settings))

rivals <- Sys.getenv("RIVALS", "yes") == "yes"
shift <- as.integer(Sys.getenv("SEED_SHIFT", 0))
workers <- as.integer(Sys.getenv("WORKERS", max(1, detectCores())))
cl <- makeCluster(workers)
invisible(clusterCall(cl, load_code, code))

clock <- proc.time()[3]
need <- tables_needed(all_settings[use])
seed_of <- function(key) Reduce(function(h, u) (h * 131 + u) %% 2147483629, utf8ToInt(key), 8100)
tabs <- parLapplyLB(cl, seq_len(nrow(need)), function(i, need, seed_of) {
  x <- need[i, ]
  set.seed(seed_of(x$key))
  excess_table(x$n1, x$n0, x$scale, x$rule, if (x$scale == "continuous") 4000 else 20000)
}, need, seed_of, chunk.size = 1)
names(tabs) <- need$key
clusterExport(cl, c("tabs", "all_settings"))
cat(sprintf("%d tables, %.0f seconds\n", length(tabs), proc.time()[3] - clock))

for (j in use) {
  file <- file.path(out, sprintf("setting_%02d.rds", j))
  if (file.exists(file)) next
  clock <- proc.time()[3]
  got <- parLapplyLB(cl, seq_len(reps), function(r, j, rivals, shift) {
    set.seed(j * 100000 + r + shift)
    cbind(setting = all_settings[[j]]$label, rep = r, one_review(all_settings[[j]], tabs, rivals))
  }, j, rivals, shift, chunk.size = 10)
  saveRDS(do.call(rbind, got), file)
  cat(sprintf("%2d %-36s %4d repeats, %.1f seconds\n", j, all_settings[[j]]$label, reps, proc.time()[3] - clock))
}
stopCluster(cl)
