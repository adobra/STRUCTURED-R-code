# Tables 1-3 of the manuscript (single-component simulations, Sections 5.2-5.4).
#   Rscript run_tables123.R [cores] [replications] [output folder]
# About 4,150 tasks (20 settings x 4-5 methods x 50 replications), 6,000 sweeps each. Finished tasks are
# skipped, so the script can be stopped and restarted. A pilot run: Rscript run_tables123.R 8 2
library(structured)
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else parallel::detectCores()
reps <- if (length(args) >= 2) as.integer(args[2]) else 50
out <- if (length(args) >= 3) args[3] else "results_tables123"
print(system.time(print(run_tables123(out, reps = reps, cores = cores))))
tabs <- tables123(out)
for (nm in names(tabs)) {
  cat("\n%", nm, "\n", tabs[[nm]], "\n")
  writeLines(tabs[[nm]], file.path(out, paste0(nm, ".tex")))
}
