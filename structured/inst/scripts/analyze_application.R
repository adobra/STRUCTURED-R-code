# The results of Section 6 of the manuscript and of Section S6 of the Supplementary Material from the chains of
# run_application.R:
#   Section 6.1   split R-hat, co-clustering differences between chains, effective sample sizes, the two modes
#                 under G_crime (switches between them), Figure 2, the tempering ladders and swap rates
#                 (Section S4.2);
#   Section 6.2   posterior of K+ and of the orders, point estimates of the partitions, co-clustering
#                 probabilities, Table 6 (tables/table6.tex), Figure 3, the tests of conditional
#                 independence: Table 7 (tables/table7.tex) and the numbers around it (tables/ci_tests_summary.txt);
#   Section 4.2   the condition of Proposition 4.2 at the posterior mean and at posterior draws of Omega
#                 (tables/offdiag_condition.txt);
#   Section S6    Table S2 (tables/tableS2.tex, tables/ci_observed_summary.txt);
#   Section S4.2  the exact draw of the links and the fallback mode search for m(S) in the chains
#                 (application_progress(), printed first).
#   Rscript analyze_application.R [cores] [output folder] [burn-in]
# The tests take a few hours on one core (less with several cores; their intermediate results are saved in
# <output folder>/tables and reused).
library(structured)
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 1L
out <- if (length(args) >= 2) args[2] else "results_application"
burn <- if (length(args) >= 3) as.integer(args[3]) else structured:::APP_DEFAULTS$burn
analyze_application(out, burn = burn, cores = cores)
