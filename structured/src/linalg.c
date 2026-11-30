/*
 * linalg.c -- the symmetric matrix-variate normal law SN(M, Omega, Upsilon) (Definition 3.2).
 *
 *   log SN(X; M, Omega, Upsilon) = -q/2 log(2 pi) + 1/2 log det Q - 1/2 tr[Omega R Upsilon R],
 *   R = X - M, q = p(p+1)/2, Q = D_p'(Omega x Upsilon) D_p.
 *
 * When Omega = U diag(lam) U' and Upsilon = U diag(eta) U' share the eigenvectors U,
 *   log det Q = sum_{i<=j} log(lam_i eta_j + lam_j eta_i) - p log 2              (Prop. 3.2(a), Eq. (13))
 *   tr[Omega R Upsilon R] = sum_{i,j} lam_i eta_j y_ij^2,  Y = U' R U                (Eq. (12))
 * so the log-likelihood of n matrices depends on them only through W = sum_w Y_w o Y_w.
 */
#include <stdlib.h>
#include <string.h>
#include "structured.h"

#ifdef STANDALONE_TEST
extern void dsyev_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda, double *w,
                   double *work, const int *lwork, int *info, size_t, size_t);
#define CALL_DSYEV(n, a, w, work, lwork, info) dsyev_("V", "U", n, a, n, w, work, lwork, info, 1, 1)
#else
#define USE_FC_LEN_T
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif
#define CALL_DSYEV(n, a, w, work, lwork, info) F77_CALL(dsyev)("V", "U", n, a, n, w, work, lwork, info FCONE FCONE)
#endif

/* Eigen-decomposition of a symmetric p x p matrix A (not modified): values in ascending order and the
   corresponding orthonormal eigenvectors (columns of `vectors`). Returns the LAPACK info code. */
int sym_eigen(int p, const double *A, double *values, double *vectors)
{
    int info = 0, lwork = -1;
    double wq;
    memcpy(vectors, A, sizeof(double) * p * p);
    CALL_DSYEV(&p, vectors, values, &wq, &lwork, &info);         /* workspace query */
    lwork = (int) wq;
    double *work = (double *) malloc(sizeof(double) * (lwork > 1 ? lwork : 1));
    CALL_DSYEV(&p, vectors, values, work, &lwork, &info);
    free(work);
    return info;
}

/* Q = D_p'(Omega x Upsilon) D_p, the q x q precision matrix of vecp(X) (Proposition 3.1(a)).
   With s = (i, j), t = (k, l), i <= j, k <= l:
     Q[s, t] = Omega_jl Ups_ik + [k != l] Omega_jk Ups_il + [i != j] Omega_il Ups_jk
               + [i != j][k != l] Omega_ik Ups_jl.                                                  */
void q_matrix(int p, const double *Om, const double *Up, double *Q)
{
    int q = p * (p + 1) / 2;
    int *I = (int *) malloc(sizeof(int) * q), *J = (int *) malloc(sizeof(int) * q);
    int s = 0;
    for (int i = 0; i < p; i++)
        for (int j = i; j < p; j++) { I[s] = i; J[s] = j; s++; }
#define OM(a, b) Om[(a) + (b) * p]
#define UP(a, b) Up[(a) + (b) * p]
    for (int t = 0; t < q; t++) {
        int k = I[t], l = J[t], offt = (k != l);
        for (s = 0; s < q; s++) {
            int i = I[s], j = J[s], offs = (i != j);
            double v = OM(j, l) * UP(i, k);
            if (offt) v += OM(j, k) * UP(i, l);
            if (offs) v += OM(i, l) * UP(j, k);
            if (offs && offt) v += OM(i, k) * UP(j, l);
            Q[s + t * q] = v;
        }
    }
#undef OM
#undef UP
    free(I);
    free(J);
}

/* log det Q when Omega and Upsilon share their eigenvectors; -Inf if a factor is not positive. */
double logdetQ_spectral(int p, const double *lam, const double *eta)
{
    double s = 0.0;
    for (int i = 0; i < p; i++)
        for (int j = i; j < p; j++) {
            double v = lam[i] * eta[j] + lam[j] * eta[i];
            if (!(v > 0.0)) return -INFINITY;
            s += log(v);
        }
    return s - p * log(2.0);
}

/* W = sum_w (U' R_w U) o (U' R_w U) for the n residual matrices R (p x p x n).
   work: at least 2 p^2 doubles. W is overwritten. */
void rotated_sq(int p, int n, const double *R, const double *U, double *W, double *work)
{
    double *T = work, *Y = work + p * p;
    memset(W, 0, sizeof(double) * p * p);
    for (int w = 0; w < n; w++) {
        const double *Rw = R + (size_t) w * p * p;
        for (int j = 0; j < p; j++)                    /* T = R_w U */
            for (int i = 0; i < p; i++) {
                double v = 0.0;
                for (int k = 0; k < p; k++) v += Rw[i + k * p] * U[k + j * p];
                T[i + j * p] = v;
            }
        for (int j = 0; j < p; j++)                    /* Y = U' T */
            for (int i = 0; i < p; i++) {
                double v = 0.0;
                for (int k = 0; k < p; k++) v += U[k + i * p] * T[k + j * p];
                Y[i + j * p] = v;
            }
        for (int k = 0; k < p * p; k++) W[k] += Y[k] * Y[k];
    }
}

/* Log-likelihood of several groups of matrices that share Omega = U diag(lam) U', group g having
   Upsilon_g = sum_k coef_g[k] Omega^k, i.e. eta_gi = sum_k coef_g[k] lam_i^k (Eqs. 8-10).
   Returns -Inf if some eta_gi <= 0. work: at least 3 p^2 + p doubles. */
double spectral_loglik(int p, const double *lam, const double *U, int ngroups, const SpecGroup *groups,
                       double *work)
{
    double q = 0.5 * p * (p + 1), tot = 0.0;
    double *eta = work, *W = work + p, *w2 = work + p + p * p;
    for (int g = 0; g < ngroups; g++) {
        const SpecGroup *G = groups + g;
        for (int i = 0; i < p; i++) {                  /* eta_i = sum_k coef[k] lam_i^k (Horner) */
            double v = 0.0;
            for (int k = G->ncoef - 1; k >= 0; k--) v = v * lam[i] + G->coef[k];
            eta[i] = v;
            if (!(v > 0.0)) return -INFINITY;
        }
        if (G->n == 0) continue;
        double ld = logdetQ_spectral(p, lam, eta);
        if (ld == -INFINITY) return -INFINITY;
        rotated_sq(p, G->n, G->R, U, W, w2);
        double quad = 0.0;
        for (int j = 0; j < p; j++)
            for (int i = 0; i < p; i++) quad += lam[i] * W[i + j * p] * eta[j];
        tot += -0.5 * G->n * q * LOG2PI + 0.5 * G->n * ld - 0.5 * quad;
    }
    return tot;
}
