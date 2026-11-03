# Code to replicate the numerical experiments and data analysis in "Bayesian Gaussian Mixture Modeling for Symmetric Matrix Variate Data"

The R package `structured` reproduces the numerical results of the manuscript
"Bayesian Gaussian Mixture Modeling for Symmetric Matrix Variate Data":

- Tables 1–3: the single-component simulations of Section 5 (STRUCTURED-RO, FIXED, STRUCTURED-FP, SN-IND, MVGGM);
- Tables 4–5: the mixture and hidden Markov model simulations of Section 5;
- Table 7, Figures 2 and 3: the analysis of the human activity overlap data of Section 6, together with the
  convergence statistics and the two posterior modes under G_crime reported in the text.

It is a port of the Python implementation in `SimulationStudy-version1`, written to be read. The model logic,
the order of the moves and the summaries are written in R, with comments that refer to the equations and
sections of the manuscript and of the Supplementary Material. Only the operations that the samplers call
thousands of times per sweep are written in C:

| C file | What it computes |
|---|---|
| `src/linalg.c` | the precision matrix Q of vecp(X), the spectral log-likelihood of the symmetric matrix-variate normal law (Eqs. 9–10), eigen-decompositions (LAPACK) |
| `src/gwishart.c` | the Cholesky completion and one sweep of the Metropolis–Hastings algorithm of Dobra, Lenkoski and Rodriguez (2011) for G-Wishart matrices, with the likelihoods of the five models |
| `src/marginal.c` | the marginal likelihood m(S) of a component with its link integrated out (Eq. 16) and a draw of the link |
| `src/init.c` | the `.Call` interface |

## Installation

Requires R (≥ 4.0) and a C compiler (Rtools on Windows, the Xcode command line tools on macOS). There are no
dependencies beyond the packages that come with R. From this folder:

```
R CMD INSTALL structured
Rscript structured/tests/test_reference.R      # checks, about a minute
```

The checks compare the R and C functions with reference values computed by the Python code
(`structured/inst/testdata/reference_values.R`), check that the G-Wishart sampler reproduces a Wishart law, and
run every sampler for a few sweeps.

## Reproducing the results

The scripts are in `structured/inst/scripts` (also installed with the package, see
`system.file("scripts", package = "structured")`). Each writes its results to a folder of the current directory.
Every task (a replication, or a chain) saves its own result file, and finished tasks are skipped, so a run can be
stopped and restarted at any time. Tasks run in parallel with `parallel::mclapply` (on Windows, use one core or run
several R sessions).

```
Rscript structured/inst/scripts/run_tables123.R 24        # Tables 1-3: 4,150 tasks of 6,000 sweeps
Rscript structured/inst/scripts/run_mixhmm.R 24           # Tables 4-5: 260 chains of 2,000 sweeps
Rscript structured/inst/scripts/run_application.R 24      # Section 6: 24 chains of 4,000 sweeps x 4 replicas
```

The first argument is the number of cores. `run_tables123.R` and `run_mixhmm.R` take the number of replications as a
second argument (`Rscript run_tables123.R 8 2` is a quick pilot); `run_application.R` takes the number of sweeps
(a finished run is extended by calling it again with a larger number). Each script prints the LaTeX tabulars of its
tables and writes them to the results folder; `run_application.R` also writes the two figures.

Run times are of the same order as those of the Python code: Tables 1–3 take about 15–20 core-hours, Tables 4–5
about 150 core-hours, and the analysis of Section 6 several days (one sweep of the four replicas of a chain
takes 20–45 s for p = 40).

## Relation to the Python implementation

- The true parameters of the simulation settings were generated once by the Python code and are read from
  `structured/inst/extdata` (`settings_tables123.R`, `design_mixhmm.R`), so the R code uses exactly the settings of
  the manuscript. The data of Section 6 (the 11 weekly sociomatrices and the three graphs) are in the same folder.
- The samplers perform the same moves, in the same order, with the same priors, proposals and adaptation rules.
  The C routines were checked against the Python functions with shared random-number streams
  (`dev/test_c_against_python.py`): they give the same results up to rounding.
- The random numbers come from R's generator, so the individual draws differ from those of the Python runs, and
  the numbers in the tables agree with those of the manuscript up to Monte Carlo error.
- Not included: Figure 1 and the figures and table describing the data (Figures S1, S2 and Table 6), which were
  produced from the LFCM output and the raw data by the Python scripts in `SimulationStudy-version1/figures`.

## Layout

| Path | Contents |
|---|---|
| `structured/R/sn.R` | the symmetric matrix-variate normal law: vecp, Q, P (Eq. 14), the diagonal given the off-diagonal entries (Eq. 15), simulation |
| `structured/R/gwishart.R` | G-Wishart prior draws, the Cholesky parameterization, the interface to the DLR sweep |
| `structured/R/components.R` | the single-component models and their moves (Section S2.1) |
| `structured/R/single_sampler.R` | the sampler of Tables 1–3 (component, mean, diagonals) |
| `structured/R/collapsed.R` | the mixture and HMM sampler (Sections S2.2 and S3) |
| `structured/R/simulations.R` | the simulation study and Tables 1–5 |
| `structured/R/application.R` | Section 6: chains with parallel tempering, summaries, Table 7, the modes under G_crime |
| `structured/R/figures.R` | Figures 2 and 3 |
| `structured/R/data.R`, `utils.R` | data, settings and helpers |
| `dev/` | the checks of the C code against Python, and the scripts that exported the settings and reference values |

The code was written without access to an R installation. The C routines were compiled and tested stand-alone
against the Python implementation, and the R code was reviewed line by line against it. The first run of
`tests/test_reference.R` is therefore the first execution of the R code; please report any failure.
