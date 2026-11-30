# Tables 4-5 of the manuscript (mixture and hidden Markov model simulations, Sections 5.5-5.6), and the numbers
# quoted in the text of these sections (summary45, which also reports the exact draw of the links and the share of
# the fallback mode search for m(S), Section S4.2 of the Supplementary Material).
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
summary45(out)
