/*
 * rng_stub.c -- stand-alone build of the C routines for testing them against the Python implementation
 * (dev/test_c_against_python.py). Not part of the R package.
 *
 * The random numbers are read from three streams (uniform, normal, exponential) supplied by the test, so
 * that the C routines and the Python functions, fed the same streams, must produce identical results.
 */
#include <stdlib.h>
#include "../structured/src/structured.h"

static const double *U_s, *N_s, *E_s;
static int U_i, N_i, E_i, U_n, N_n, E_n;

void set_streams(const double *u, int nu, const double *z, int nz, const double *e, int ne)
{
    U_s = u; N_s = z; E_s = e; U_n = nu; N_n = nz; E_n = ne; U_i = N_i = E_i = 0;
}
void used_streams(int *out) { out[0] = U_i; out[1] = N_i; out[2] = E_i; }

double rng_unif(void) { if (U_i >= U_n) abort(); return U_s[U_i++]; }
double rng_norm(void) { if (N_i >= N_n) abort(); return N_s[N_i++]; }
double rng_exp(void)  { if (E_i >= E_n) abort(); return E_s[E_i++]; }

/* ---- flat entry points for ctypes ---------------------------------------------------------------- */
double t_spectral_loglik(int p, const double *Omega, int ngroups, const int *n, const double *R_all,
                         const int *ncoef, const double *coef_all)
{
    double *lam = malloc(sizeof(double) * p), *U = malloc(sizeof(double) * p * p);
    double *work = malloc(sizeof(double) * (3 * p * p + p));
    SpecGroup *G = malloc(sizeof(SpecGroup) * ngroups);
    const double *r = R_all, *c = coef_all;
    for (int g = 0; g < ngroups; g++) {
        G[g].n = n[g]; G[g].R = r; G[g].ncoef = ncoef[g]; G[g].coef = c;
        r += (size_t) n[g] * p * p; c += ncoef[g];
    }
    sym_eigen(p, Omega, lam, U);
    double out = lam[0] > 0 ? spectral_loglik(p, lam, U, ngroups, G, work) : -INFINITY;
    free(lam); free(U); free(work); free(G);
    return out;
}

int t_dlr_sweep(int p, double *Phi, double *A, const int *adj, int type,
                int ngroups, const int *n, const double *R_all, const int *ncoef, const double *coef_all,
                double nn, double cst, const double *S, const double *Linv, double ld_fixed,
                double beta, double *ll_cur, double z, double delta, const double *D, double *log_sd,
                int fix11, int adapt, double adapt_rate)
{
    SpecGroup *G = malloc(sizeof(SpecGroup) * (ngroups > 0 ? ngroups : 1));
    const double *r = R_all, *c = coef_all;
    for (int g = 0; g < ngroups; g++) {
        G[g].n = n[g]; G[g].R = r; G[g].ncoef = ncoef[g]; G[g].coef = c;
        r += (size_t) n[g] * p * p; c += ncoef[g];
    }
    Lik lik = {type, ngroups, G, nn, cst, S, Linv, ld_fixed};
    int acc = dlr_sweep(p, Phi, A, adj, &lik, beta, ll_cur, z, delta, D, log_sd, fix11, adapt, adapt_rate, 0.3);
    free(G);
    return acc;
}
