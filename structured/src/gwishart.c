/*
 * gwishart.c -- G-Wishart matrices in the Cholesky parameterization Omega = Phi' Phi.
 *
 * Phi is upper triangular with phi_ii > 0. Its free elements are phi_ii and phi_ij, i < j, (i, j) in E;
 * the other elements are determined by the completion of Roverato (2002):
 *     phi_ij = -(1 / phi_ii) sum_{k < i} phi_ki phi_kj,    i < j, (i, j) not in E   (phi_0j = 0).
 *
 * dlr_sweep() is one sweep of the Metropolis-Hastings algorithm of Dobra, Lenkoski and Rodriguez (2011,
 * Section 2.2): every free element is perturbed in turn (normal proposal for phi_ij, normal truncated to
 * (0, Inf) for phi_ii) and the move is accepted with the probability given in Section S4.1 of the
 * Supplementary Material. The prior of the updated matrix A is Wis_G(delta, z D) expressed in the free
 * Cholesky coordinates, prod_i phi_ii^{delta + v_i - 1} exp(-z tr(A D) / 2), v_i = #{j > i : (i,j) in E}.
 * With fix11 = 1 the element phi_11 = 1 is not updated, so that A stays in S_G = {A : a_11 = 1}.
 */
#include <stdlib.h>
#include <string.h>
#include "structured.h"

/* Recompute the non-free elements of the rows start, ..., p-1 of Phi (in place). */
void chol_complete(int p, double *Phi, const int *adj, int start)
{
    for (int i = (start > 0 ? start : 0); i < p; i++)
        for (int j = i + 1; j < p; j++) {
            if (adj[i + j * p]) continue;                         /* free element */
            if (i == 0) { Phi[j * p] = 0.0; continue; }
            double s = 0.0;
            for (int k = 0; k < i; k++) s += Phi[k + i * p] * Phi[k + j * p];
            Phi[i + j * p] = -s / Phi[i + i * p];
        }
}

/* log Phi(x), the log of the standard normal distribution function. */
static double log_norm_cdf(double x)
{
    if (x > -30.0) return log(0.5 * erfc(-x / sqrt(2.0)));
    return -0.5 * x * x - log(-x) - 0.5 * LOG2PI;              /* far lower tail */
}

/* A draw from N(mu, sd^2) truncated to (0, Inf): naive rejection, or the exponential rejection sampler
   of Robert (1995) when the truncation point is far in the upper tail. */
static double rtruncnorm_lower0(double mu, double sd)
{
    double a = -mu / sd;
    if (a < 0.5) {
        for (;;) { double x = rng_norm(); if (x > a) return mu + sd * x; }
    }
    double alpha = 0.5 * (a + sqrt(a * a + 4.0));
    for (;;) {
        double x = a + rng_exp() / alpha;
        if (log(rng_unif()) < -0.5 * (x - alpha) * (x - alpha)) return mu + sd * x;
    }
}

/* A = Phi' Phi */
static void crossprod_upper(int p, const double *Phi, double *A)
{
    for (int j = 0; j < p; j++)
        for (int i = 0; i <= j; i++) {
            double v = 0.0;
            for (int k = 0; k <= i; k++) v += Phi[k + i * p] * Phi[k + j * p];
            A[i + j * p] = A[j + i * p] = v;
        }
}

/* The log-likelihood as a function of the matrix A being updated (Omega or Upsilon).
   work: at least 8 p^2 + 4 p doubles. */
double lik_eval(int p, const Lik *lik, const double *A, const double *Phi, double *work)
{
    switch (lik->type) {
    case LIK_NONE:
        return 0.0;
    case LIK_SPECTRAL: {                      /* STRUCTURED-RO, -FP and the mixture given the links */
        double *lam = work, *U = work + p, *w2 = work + p + p * p;
        if (sym_eigen(p, A, lam, U) != 0 || !(lam[0] > 0.0)) return -INFINITY;
        return spectral_loglik(p, lam, U, lik->ngroups, lik->groups, w2);
    }
    case LIK_SNGEN: {                         /* SN-IND: log det Q(B, A) from the eigenvalues of Linv A Linv' */
        if (lik->n == 0) return 0.0;
        double *T = work, *C = work + p * p, *g = work + 2 * p * p, *V = work + 2 * p * p + p;
        const double *L = lik->Linv;
        for (int j = 0; j < p; j++)           /* T = Linv A */
            for (int i = 0; i < p; i++) {
                double v = 0.0;
                for (int k = 0; k < p; k++) v += L[i + k * p] * A[k + j * p];
                T[i + j * p] = v;
            }
        for (int j = 0; j < p; j++)           /* C = T Linv' */
            for (int i = 0; i < p; i++) {
                double v = 0.0;
                for (int k = 0; k < p; k++) v += T[i + k * p] * L[j + k * p];
                C[i + j * p] = v;
            }
        for (int j = 0; j < p; j++)
            for (int i = 0; i < j; i++) C[i + j * p] = C[j + i * p] = 0.5 * (C[i + j * p] + C[j + i * p]);
        if (sym_eigen(p, C, g, V) != 0 || !(g[0] > 0.0)) return -INFINITY;
        double ld = (p + 1) * lik->ld_fixed;
        for (int i = 0; i < p; i++) {
            ld += log(g[i]);
            for (int j = i + 1; j < p; j++) ld += log(g[i] + g[j]);
        }
        double tr = 0.0;
        for (int k = 0; k < p * p; k++) tr += A[k] * lik->S[k];
        return lik->cst + 0.5 * lik->n * ld - 0.5 * tr;
    }
    case LIK_MN: {                            /* MVGGM: log det A = 2 sum log phi_ii */
        if (lik->n == 0) return 0.0;
        double ld = 0.0, tr = 0.0;
        for (int i = 0; i < p; i++) ld += 2.0 * log(fabs(Phi[i + i * p]));
        for (int k = 0; k < p * p; k++) tr += A[k] * lik->S[k];
        return lik->cst + 0.5 * lik->n * p * ld - 0.5 * tr;
    }
    }
    return -INFINITY;
}

static int all_finite(int n, const double *x)
{
    for (int i = 0; i < n; i++) if (!isfinite(x[i])) return 0;
    return 1;
}

/* One DLR sweep over the free elements of Phi. On exit Phi and A = Phi' Phi hold the new state, *ll_cur its
   untempered log-likelihood, and log_sd the (adapted) log proposal standard deviations, one per free element
   in the order (0,0), (0,j in E), (1,1), (1,j in E), ... Returns the number of accepted proposals. */
int dlr_sweep(int p, double *Phi, double *A, const int *adj, const Lik *lik, double beta,
              double *ll_cur, double z, double delta, const double *D, double *log_sd, int fix11,
              int adapt, double adapt_rate, double target_acc)
{
    int pp = p * p, n_acc = 0, e = -1;
    double *Phi_new = (double *) malloc(sizeof(double) * pp);
    double *A_new = (double *) malloc(sizeof(double) * pp);
    double *work = (double *) malloc(sizeof(double) * (8 * pp + 4 * p));
    int *v = (int *) malloc(sizeof(int) * p);
    for (int i = 0; i < p; i++) {
        v[i] = 0;
        for (int j = i + 1; j < p; j++) v[i] += adj[i + j * p] ? 1 : 0;
    }
    crossprod_upper(p, Phi, A);
    double trAD = 0.0;
    for (int k = 0; k < pp; k++) trAD += A[k] * D[k];

    for (int k = 0; k < p; k++)
        for (int h = k; h < p; h++) {
            if (h != k && !adj[k + h * p]) continue;
            e++;                                                  /* index of the free element (k, h) */
            if (fix11 && k == 0 && h == 0) continue;
            double sd = exp(log_sd[e]), log_q = 0.0;
            memcpy(Phi_new, Phi, sizeof(double) * pp);
            if (k == h) {                                         /* diagonal: truncated normal proposal */
                double old = Phi[k + k * p];
                double nw = rtruncnorm_lower0(old, sd);
                Phi_new[k + k * p] = nw;
                log_q = log_norm_cdf(old / sd) - log_norm_cdf(nw / sd)
                        + (delta + v[k] - 1.0) * (log(nw) - log(old));
                chol_complete(p, Phi_new, adj, k);
            } else {                                              /* off-diagonal: normal proposal */
                Phi_new[k + h * p] = Phi[k + h * p] + sd * rng_norm();
                chol_complete(p, Phi_new, adj, k + 1);
            }
            crossprod_upper(p, Phi_new, A_new);
            double trAD_new = 0.0;
            for (int t = 0; t < pp; t++) trAD_new += A_new[t] * D[t];
            if (!isfinite(trAD_new) || !all_finite(pp, Phi_new)) {
                if (adapt) log_sd[e] += adapt_rate * (0.0 - target_acc);
                continue;
            }
            double acc_prob = 0.0, ll_new = lik_eval(p, lik, A_new, Phi_new, work);
            if (ll_new != -INFINITY) {
                double log_r = beta * (ll_new - *ll_cur) - 0.5 * z * (trAD_new - trAD) + log_q;
                acc_prob = (log_r == log_r) ? (log_r >= 0.0 ? 1.0 : exp(log_r)) : 0.0;
            }
            if (acc_prob > 0.0 && rng_unif() < acc_prob) {
                memcpy(Phi, Phi_new, sizeof(double) * pp);
                memcpy(A, A_new, sizeof(double) * pp);
                trAD = trAD_new;
                *ll_cur = ll_new;
                n_acc++;
            }
            if (adapt) log_sd[e] += adapt_rate * (acc_prob - target_acc);
        }
    free(Phi_new); free(A_new); free(work); free(v);
    return n_acc;
}
