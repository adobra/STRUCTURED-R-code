# Section 6 of the manuscript: six models (mixture and HMM x G_crime, G_youth, G_earn), 4 chains of 4,000
# sweeps with 4 tempered replicas each; Table 7, the two modes under G_crime, and Figures 2 and 3.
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
res <- summarize_application(out, burn = mc$burn)
tab <- table_application(res)
cat("\n% Table 7\n", tab, "\n")
writeLines(tab, file.path(out, "table7.tex"))
print(crime_modes(out, burn = mc$burn))
figure_convergence(out, file.path(out, "fig_convergence_application.pdf"), burn = mc$burn)
figure_cocluster(out, file.path(out, "fig_cocluster_fixed.pdf"), burn = mc$burn)
