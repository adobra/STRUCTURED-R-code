/*
 * structured.h -- declarations shared by the C routines of the package.
 *
 * The C code contains only the operations that the samplers call thousands of times per sweep:
 *   linalg.c    the precision matrix Q of vecp(X), the spectral log-likelihood of the symmetric
 *               matrix-variate normal law, and a symmetric eigen-decomposition (LAPACK);
 *   gwishart.c  the Cholesky completion of Roverato (2002) and one sweep of the Metropolis-Hastings
 *               algorithm of Dobra, Lenkoski and Rodriguez (2011, Section 2.2) for G-Wishart matrices;
 *   marginal.c  the marginal likelihood m(S) of a component with its link (a, b, m) integrated out
 *               (Eq. (19) of the manuscript), and an exact draw of the link from its conditional distribution.
 * Everything else (model logic, the order of the moves, summaries) is written in R.
 *
 * Conventions: matrices are stored column-major (as in R), so A[i + j * p] is the entry in row i and
 * column j (0-based). vecp(X) lists x_ij, i <= j, row by row: (0,0), (0,1), ..., (0,p-1), (1,1), ...
 * (the order of numpy.triu_indices, used by the reference implementation).
 *
 * Random numbers: the routines draw from the generator of R through rng_unif(), rng_norm() and rng_exp(),
 * which are defined in init.c (R build) or in dev/rng_stub.c (stand-alone tests against Python).
 */
#ifndef STRUCTURED_H
#define STRUCTURED_H

#include <math.h>
#include <stddef.h>

#define LOG2PI 1.8378770664093454836      /* log(2 pi) */

/* ---- random numbers (R's generator in the package) ---------------------------------------------- */
double rng_unif(void);                    /* U(0, 1)        */
double rng_norm(void);                    /* N(0, 1)        */
double rng_exp(void);                     /* Exp(1)         */

/* ---- linalg.c ------------------------------------------------------------------------------------- */
int    sym_eigen(int p, const double *A, double *values, double *vectors);   /* ascending eigenvalues  */
void   q_matrix(int p, const double *Omega, const double *Ups, double *Q);   /* Q = D'(Omega x Ups)D   */
double logdetQ_spectral(int p, const double *lam, const double *eta);        /* Prop. 3.2(a)           */
void   rotated_sq(int p, int n, const double *R, const double *U, double *W, double *work);

/* A group of matrices that share Upsilon = sum_k coef[k] Omega^k (a component of the mixture). */
typedef struct {
    int n;                 /* number of matrices                                   */
    const double *R;       /* residuals X_w - M, p x p x n                          */
    int ncoef;             /* number of polynomial coefficients                     */
    const double *coef;    /* eta_i = sum_k coef[k] lam_i^k                         */
} SpecGroup;

double spectral_loglik(int p, const double *lam, const double *U, int ngroups, const SpecGroup *groups,
                       double *work);

/* ---- gwishart.c ----------------------------------------------------------------------------------- */
void   chol_complete(int p, double *Phi, const int *adj, int start);

enum { LIK_NONE = 0, LIK_SPECTRAL = 1, LIK_SNGEN = 2, LIK_MN = 3 };

typedef struct {
    int type;
    /* LIK_SPECTRAL: groups of matrices sharing the matrix being updated (Omega)                    */
    int ngroups;
    const SpecGroup *groups;
    /* LIK_SNGEN (SN-IND) and LIK_MN (MVGGM): ll(A) = cst + 0.5 n c(A) - 0.5 <A, S>, where c(A) is
       log det Q(B, A) for SN-IND (B fixed, B = Linv' Linv inverse) and p log det A for MVGGM    */
    double n, cst;
    const double *S;
    const double *Linv;    /* inverse Cholesky factor of the fixed matrix B (SN-IND only)            */
    double ld_fixed;       /* log det B (SN-IND only)                                                 */
} Lik;

double lik_eval(int p, const Lik *lik, const double *A, const double *Phi, double *work);

int    dlr_sweep(int p, double *Phi, double *A, const int *adj, const Lik *lik, double beta,
                 double *ll_cur, double z, double delta, const double *D, double *log_sd, int fix11,
                 int adapt, double adapt_rate, double target_acc);

/* ---- marginal.c ----------------------------------------------------------------------------------- */
double cluster_logmarg(int p, const double *lam, const double *W, double n, double beta,
                       const double *logpm, double prune, int ngh, const double *gx, const double *gw,
                       int want_draw, double *draw);
/* counters since the last reset (LINK_STATS and MODE_STATS of the Python code): out[0..3] = proposals, accepted
   draws, bound exceedances and the largest excess of a proposal over its bound, of the exact link draw; out[0..1] =
   orders whose mode was searched and fallbacks to the robust mode search, of m(S). With reset, set them to zero. */
void   link_draw_stats(double *out, int reset);
void   mode_search_stats(double *out, int reset);

#endif
