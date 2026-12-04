# Code to replicate the numerical experiments and data analysis in "Bayesian Gaussian Mixture Modeling for Symmetric Matrix Variate Data"

The R package `structured` reproduces the numerical results of the manuscript
"Bayesian Gaussian Mixture Modeling for Symmetric Matrix Variate Data" and of its Supplementary Material:

| Result | Section | Function | Script |
|---|---|---|---|
| Tables 1–3: single-component simulations (STRUCTURED-RO, FIXED, STRUCTURED-FP, SN-IND, MVGGM) | 5.2–5.4 | `run_tables123()`, `tables123()` | `run_tables123.R` |
| Tables 4–5: mixture and hidden Markov model simulations, and the numbers quoted in the text | 5.5–5.6 | `run_mixhmm()`, `tables45()`, `summary45()` | `run_mixhmm.R` |
| The six fitted models: convergence statistics (split R-hat, co-clustering differences between chains, effective sample sizes), the two posterior modes under G_crime, the tempering ladders | 6.1 | `run_application()`, `summarize_application()`, `crime_modes()` | `run_application.R` |
| Table 6 (including the posterior medians of a_l/b_l), Figures 2 and 3, point estimates of the partitions, posterior of the orders | 6.1–6.2 | `table_application()`, `figure_convergence()`, `figure_cocluster()` | `run_application.R`, `analyze_application.R` |
| Table 7: Bayesian tests of conditional independence between overlaps, and the numbers quoted around it | 6.2 | `ci_tests()` | `analyze_application.R` |
| The condition of Proposition 4.2 at the posterior mean and at posterior draws of Omega | 6 | `offdiag_identification_check()` | `analyze_application.R` |
| Table S2: the tests given the observed overlaps only | S6 | `ci_observed_tests()` | `analyze_application.R` |
| The exact draw of the links (acceptance rate, bound exceedances) and the share of the orders whose mode search for m(S) needed the fallback search, in the simulations of Section 5 and in the chains of Section 6 (diagnostics not reported in the article) | S4.2 | `summary45()`, `application_progress()` | `run_mixhmm.R`, `analyze_application.R` |

`analyze_application()` produces every result of Section 6 and of Section S6 from the finished chains.
While the chains of Section 6 run, `application_progress("results_application")` reports, from their checkpoints,
the progress and the health of every chain: sweeps done, seconds per sweep and hours left, the acceptance rate and
the bound exceedances of the exact link draw, the share of the fallback mode search for m(S), the swap rates of the
tempering ladder and the number of components over the last 200 sweeps.

The diagonal of the shared mean M is fixed at zero in both samplers (Section 4.4 of the manuscript): it does not enter the likelihood of the observed off-diagonal elements, and sampling it would only add a parameter whose posterior equals its prior.

The model logic, the order of the moves and the summaries are written in R, with comments that refer to the
equations and sections of the manuscript and of the Supplementary Material (Section S4.1: the samplers of the
single-component models; Section S4.2: the sampler of the mixture model, whose steps are numbered as in the
code; Section S5: the hidden Markov model). Only the operations that the samplers call thousands of times per
sweep are written in C:

| C file | What it computes |
|---|---|
| `src/linalg.c` | the precision matrix Q of vecp(X), the spectral log-likelihood of the symmetric matrix-variate normal law (Eqs. (8)–(9)), eigen-decompositions (LAPACK) |
| `src/gwishart.c` | the Cholesky completion and one sweep of the Metropolis–Hastings algorithm of Dobra, Lenkoski and Rodriguez (2011) for G-Wishart matrices, with the likelihoods of the five models |
| `src/marginal.c` | the marginal likelihood m(S) of a component with its link integrated out (Eq. (15)), and the exact draw of the link by rejection sampling (Step 5 of Section S4.2) |
| `src/init.c` | the `.Call` interface |

## Installation

Requires R (≥ 4.0) and a C compiler (Rtools on Windows, the Xcode command line tools on macOS). There are no
dependencies beyond the packages that come with R. From this folder:

```
R CMD INSTALL structured
Rscript structured/tests/test_reference.R      # checks, a few minutes
```

## Reproducing the results

The scripts are in `structured/inst/scripts` (also installed with the package, see
`system.file("scripts", package = "structured")`). Each writes its results to a folder of the current directory.
Every task (a replication, or a chain) saves its own result file, and finished tasks are skipped, so a run can be
stopped and restarted at any time. Tasks run in parallel with `parallel::mclapply` (on Windows, use one core or run
several R sessions).

```
Rscript structured/inst/scripts/run_tables123.R 24        # Tables 1-3: 4,150 tasks of 6,000 sweeps
Rscript structured/inst/scripts/run_mixhmm.R 24           # Tables 4-5: 260 chains of 2,000 sweeps
Rscript structured/inst/scripts/run_application.R 24      # Section 6: 24 chains of 5,500 sweeps x 4 replicas,
                                                          # then every result of Sections 6 and S6
Rscript structured/inst/scripts/analyze_application.R 8   # Sections 6 and S6 again from the finished chains
```

The first argument is the number of cores. `run_tables123.R` and `run_mixhmm.R` take the number of replications as a
second argument (`Rscript run_tables123.R 8 2` is a quick pilot); `run_application.R` takes the number of sweeps
(a finished run is extended by calling it again with a larger number). Each script prints the LaTeX tabulars of its
tables and writes them to the results folder (`table1.tex` to `table5.tex`; for Section 6, `tables/table6.tex`,
`tables/table7.tex` and `tables/tableS2.tex`), together with the figures and, for Section 6, the numbers quoted in
the text (`tables/ci_tests_summary.txt`, `tables/ci_observed_summary.txt`, `tables/offdiag_condition.txt`, and the
printed summaries).

Settings, as in the manuscript:

- Tables 1–3: 50 replications per setting; 2,000 burn-in sweeps and 4,000 further sweeps per fit.
- Tables 4–5: 20 replications per setting; chains of 2,000 sweeps of which the second half is used, from three
  starting points for the mixture and two for the HMM.
- Section 6: 4 chains per model, each with 4 tempered replicas, from a single component, every week in its own
  component and two random partitions; 5,500 sweeps per chain, of which the first 500 are discarded (the proposal
  scales and the tempering ladder are adapted during the burn-in). The draws of Omega are recorded after the
  burn-in, for the tests.
- Tests of Section 6.2 (Table 7): threshold eps = 0.1; posterior odds from every second retained draw; prior odds
  from exact prior draws, 6,000, 4,000, 2,000 and 1,000 for the orders 1, 2, 3 and each larger order up to 12,
  combined with the weights Pr(m). Table S2: every sixth retained draw and 3,000 exact prior draws per graph.

For reference, the computations for the manuscript took, on a 24-core machine: Tables 1–3, about 90
core-hours (3–4 hours); Tables 4–5, about 750 core-hours (about 30 hours); the chains of Section 6, about 5 days,
with the 24 chains running in parallel (one sweep of the four replicas of a chain took about 1 minute for p = 40,
1.3 minutes under the crime graph, whose chains have more components). `analyze_application.R` takes a few hours
on one core (less with several cores).

## Layout

| Path | Contents |
|---|---|
| `structured/R/sn.R` | the symmetric matrix-variate normal law: vecp, Q, P (Eq. (11)), the diagonal given the off-diagonal entries (Eq. (14)), simulation |
| `structured/R/gwishart.R` | G-Wishart prior draws, the Cholesky parameterization, the interface to the DLR sweep |
| `structured/R/components.R` | the single-component models and their moves (Section S4.1) |
| `structured/R/single_sampler.R` | the sampler of Tables 1–3 (component, mean, diagonals) |
| `structured/R/collapsed.R` | the mixture and HMM sampler (Sections S4.2 and S5) |
| `structured/R/simulations.R` | the simulation study: Tables 1–5 and the numbers of Sections 5.5–5.6 |
| `structured/R/application.R` | Section 6: chains with parallel tempering, summaries, Table 6, the modes under G_crime, `analyze_application()` |
| `structured/R/ci_tests.R` | the tests of conditional independence (Table 7, Table S2) and the condition of Proposition 4.2 |
| `structured/R/figures.R` | Figures 2 and 3 |
| `structured/R/data.R`, `utils.R` | data, settings and helpers |
| `dev/` | the checks of the C code against Python, and the scripts that exported the settings and reference values |

