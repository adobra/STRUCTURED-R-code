# data.R -- the data of Section 2 of the manuscript and the settings of the simulation study of Section 5.
#
# inst/extdata/sociomatrices/lfcm_weekXX.csv  the 11 weekly LFCM sociomatrices of the 40 individuals
#                                             (files week02-week12 are weeks 1-11 of the manuscript)
# inst/extdata/G_crime.csv, G_youth.csv, G_earn.csv   the three demographic similarity graphs
# inst/extdata/settings_tables123.R   true parameters of the single-component settings (Tables 1-3)
# inst/extdata/design_mixhmm.R        graph, Omega and mean of the mixture and HMM settings (Tables 4-5)
# The true parameters were generated once by the Python implementation and are read from these files, so
# that the R code uses exactly the settings of the manuscript.

extdata <- function(...) {
  f <- system.file("extdata", ..., package = "structured")
  if (f == "") stop("file not found in inst/extdata: ", file.path(...))
  f
}

read_labelled_csv <- function(path) {
  A <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  dimnames(A) <- NULL
  A
}

#' The three similarity graphs (40 x 40 0/1 matrices with 87, 117 and 117 edges), in the order
#' crime, youth, earn.
load_graphs <- function() {
  out <- lapply(c("crime", "youth", "earn"), function(g) imat(read_labelled_csv(extdata(sprintf("G_%s.csv", g)))))
  names(out) <- c("crime", "youth", "earn")
  out
}

#' The N = 11 weekly sociomatrices as a 40 x 40 x 11 array. With standardize = TRUE every matrix is
#' demeaned and scaled by the mean and standard deviation of its off-diagonal entries, and its diagonal
#' (self-overlap, not defined) is set to zero; the zeros are placeholders for the missing diagonal.
load_sociomatrices <- function(standardize = TRUE) {
  files <- sprintf("lfcm_week%02d.csv", 2:12)
  X <- lapply(files, function(f) {
    S <- read_labelled_csv(extdata("sociomatrices", f))
    if (standardize) {
      off <- row(S) != col(S)
      mu <- mean(S[off])
      sdv <- sqrt(mean((S[off] - mu)^2))             # population standard deviation, as numpy's std()
      S <- (S - mu) / sdv
      diag(S) <- 0
    }
    0.5 * (S + t(S))
  })
  array(unlist(X), c(nrow(X[[1]]), ncol(X[[1]]), length(X)))
}

#' Adjacency matrix of the power graph G^(k): i ~ j if and only if 1 <= d_G(i, j) <= k.
graph_power <- function(adj, k) {
  p <- nrow(adj)
  step <- ((adj + diag(p)) > 0) * 1
  R <- diag(p)
  for (i in seq_len(k)) R <- ((R %*% step) > 0) * 1
  diag(R) <- 0
  imat(R)
}

#' The settings of Tables 1-3 (a list of settings, each with p, N, adj, Omega, Ups, M, m_true, adj_ups,
#' methods and the study it belongs to).
load_settings_tables123 <- function() {
  env <- new.env()
  sys.source(extdata("settings_tables123.R"), envir = env)
  env$settings
}

#' The design of the mixture and HMM experiments (Tables 4-5): graph, Omega, mean and the four links.
load_design_mixhmm <- function() {
  env <- new.env()
  sys.source(extdata("design_mixhmm.R"), envir = env)
  env$design
}
