# Section 6 of the manuscript: six models (mixture and HMM x G_crime, G_youth, G_earn), 4 chains of 5,500
# sweeps (the first 500 discarded) with 4 tempered replicas each, then every result of Section 6 and of
# Section S6 of the Supplementary Material (see analyze_application.R).
#   Rscript run_application.R [cores] [sweeps] [output folder]
# The 24 chains run in parallel; each keeps a checkpoint (written every 5 minutes), so the script can be
# stopped and restarted, and a finished run is extended by calling it again with a larger number of sweeps.
library(structured)
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else parallel::detectCores()
mc <- structured:::APP_DEFAULTS
if (length(args) >= 2) mc$sweeps <- as.integer(args[2])
out <- if (length(args) >= 3) args[3] else "results_application"
print(run_application(out, mc = mc, cores = cores))
if (mc$sweeps >= mc$burn + 4) {
  analyze_application(out, burn = mc$burn, cores = cores)
} else message("fewer sweeps than the burn-in: run analyze_application.R once the chains are longer")
