# Tables 4-5 of the manuscript (mixture and hidden Markov model simulations, Section 5).
#   Rscript run_mixhmm.R [cores] [replications] [output folder]
# 260 chains of 2,000 sweeps (20 replications; three starting points for the mixture, two for the HMM).
library(structured)
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else parallel::detectCores()
reps <- if (length(args) >= 2) as.integer(args[2]) else 20
out <- if (length(args) >= 3) args[3] else "results_mixhmm"
print(system.time(print(run_mixhmm(out, reps = reps, cores = cores))))
tabs <- tables45(out)
for (nm in names(tabs)) {
  cat("\n%", nm, "\n", tabs[[nm]], "\n")
  writeLines(tabs[[nm]], file.path(out, paste0(nm, ".tex")))
}
