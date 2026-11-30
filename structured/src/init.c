/*
 * init.c -- the interface between R and the C routines (.Call), and their registration.
 *
 * Every wrapper checks and converts its arguments, calls the routine of linalg.c, gwishart.c or
 * marginal.c, and returns an R object. The random numbers come from R's generator (set.seed()).
 */
#include <R.h>
#include <Rinternals.h>
#define R_NO_REMAP_RMATH
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <string.h>
#include "structured.h"

double rng_unif(void) { return unif_rand(); }
double rng_norm(void) { return norm_rand(); }
double rng_exp(void)  { return exp_rand(); }

static SEXP list_get(SEXP list, const char *name)
{
    SEXP names = getAttrib(list, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(list); i++)
        if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(list, i);
    return R_NilValue;
}

static int dim1(SEXP A) { return INTEGER(getAttrib(A, R_DimSymbol))[0]; }

/* Q = D'(Omega x Upsilon) D */
SEXP C_q_matrix(SEXP Omega, SEXP Ups)
{
    int p = dim1(Omega), q = p * (p + 1) / 2;
    SEXP Q = PROTECT(allocMatrix(REALSXP, q, q));
    q_matrix(p, REAL(Omega), REAL(Ups), REAL(Q));
    UNPROTECT(1);
    return Q;
}

/* W = sum_w (U' R_w U) o (U' R_w U) for a p x p x n array R */
SEXP C_rotated_sq(SEXP R, SEXP U, SEXP n)
{
    int p = dim1(U), nn = asInteger(n);
    SEXP W = PROTECT(allocMatrix(REALSXP, p, p));
    double *work = (double *) R_alloc(2 * p * p, sizeof(double));
    rotated_sq(p, nn, REAL(R), REAL(U), REAL(W), work);
    UNPROTECT(1);
    return W;
}

/* Convert list(list(R = array p x p x n, n = n, coef = numeric), ...) into SpecGroup structures. */
static SpecGroup *groups_from_list(SEXP groups)
{
    int G = (int) XLENGTH(groups);
    SpecGroup *out = (SpecGroup *) R_alloc(G > 0 ? G : 1, sizeof(SpecGroup));
    for (int g = 0; g < G; g++) {
        SEXP el = VECTOR_ELT(groups, g);
        SEXP coef = list_get(el, "coef");
        out[g].n = asInteger(list_get(el, "n"));
        out[g].R = REAL(list_get(el, "R"));
        out[g].ncoef = (int) XLENGTH(coef);
        out[g].coef = REAL(coef);
    }
    return out;
}

/* Log-likelihood of groups of matrices sharing Omega (eigen-decomposition computed here). */
SEXP C_spectral_loglik(SEXP Omega, SEXP groups)
{
    int p = dim1(Omega);
    double *lam = (double *) R_alloc(p, sizeof(double)), *U = (double *) R_alloc(p * p, sizeof(double));
    double *work = (double *) R_alloc(3 * p * p + p, sizeof(double));
    SpecGroup *G = groups_from_list(groups);
    if (sym_eigen(p, REAL(Omega), lam, U) != 0 || !(lam[0] > 0.0)) return ScalarReal(R_NegInf);
    return ScalarReal(spectral_loglik(p, lam, U, (int) XLENGTH(groups), G, work));
}

/* Cholesky completion of the rows start, ..., p (1-based start, as in R). */
SEXP C_chol_complete(SEXP Phi, SEXP adj, SEXP start)
{
    int p = dim1(Phi);
    SEXP out = PROTECT(duplicate(Phi));
    chol_complete(p, REAL(out), INTEGER(adj), asInteger(start) - 1);
    UNPROTECT(1);
    return out;
}

/* One DLR sweep. lik is list(type = "none" | "spectral" | "sngen" | "mn", ...) (see R/gwishart.R). */
SEXP C_dlr_sweep(SEXP Phi, SEXP adj, SEXP lik, SEXP beta, SEXP ll_cur, SEXP z, SEXP delta, SEXP D,
                 SEXP log_sd, SEXP fix11, SEXP adapt, SEXP adapt_rate)
{
    int p = dim1(Phi);
    const char *type = CHAR(STRING_ELT(list_get(lik, "type"), 0));
    Lik L;
    memset(&L, 0, sizeof(Lik));
    if (strcmp(type, "none") == 0) L.type = LIK_NONE;
    else if (strcmp(type, "spectral") == 0) {
        SEXP groups = list_get(lik, "groups");
        L.type = LIK_SPECTRAL;
        L.ngroups = (int) XLENGTH(groups);
        L.groups = groups_from_list(groups);
    } else if (strcmp(type, "sngen") == 0 || strcmp(type, "mn") == 0) {
        L.type = strcmp(type, "sngen") == 0 ? LIK_SNGEN : LIK_MN;
        L.n = asReal(list_get(lik, "n"));
        L.cst = asReal(list_get(lik, "cst"));
        L.S = REAL(list_get(lik, "S"));
        if (L.type == LIK_SNGEN) {
            L.Linv = REAL(list_get(lik, "Linv"));
            L.ld_fixed = asReal(list_get(lik, "ld_fixed"));
        }
    } else error("unknown likelihood type '%s'", type);

    SEXP Phi_out = PROTECT(duplicate(Phi)), A = PROTECT(allocMatrix(REALSXP, p, p));
    SEXP ls = PROTECT(duplicate(log_sd));
    double ll = asReal(ll_cur);
    GetRNGstate();
    int nacc = dlr_sweep(p, REAL(Phi_out), REAL(A), INTEGER(adj), &L, asReal(beta), &ll, asReal(z), asReal(delta),
                         REAL(D), REAL(ls), asLogical(fix11), asLogical(adapt), asReal(adapt_rate), 0.3);
    PutRNGstate();
    const char *nms[] = {"Phi", "Omega", "ll", "n_acc", "log_sd", ""};
    SEXP out = PROTECT(mkNamed(VECSXP, nms));
    SET_VECTOR_ELT(out, 0, Phi_out);
    SET_VECTOR_ELT(out, 1, A);
    SET_VECTOR_ELT(out, 2, ScalarReal(ll));
    SET_VECTOR_ELT(out, 3, ScalarInteger(nacc));
    SET_VECTOR_ELT(out, 4, ls);
    UNPROTECT(4);
    return out;
}

/* log m(S) of Eq. (19) and, with want_draw, an exact draw (a, b, m) of the link (Step 5 of Section S4.2). */
SEXP C_cluster_logmarg(SEXP lam, SEXP W, SEXP n, SEXP beta, SEXP logpm, SEXP prune, SEXP gx, SEXP gw,
                       SEXP want_draw)
{
    int p = (int) XLENGTH(lam), wd = asLogical(want_draw);
    double draw[3] = {NA_REAL, NA_REAL, NA_REAL};
    if (XLENGTH(logpm) != p - 1) error("logpm must have length p - 1");
    if (wd) GetRNGstate();
    double v = cluster_logmarg(p, REAL(lam), REAL(W), asReal(n), asReal(beta), REAL(logpm), asReal(prune),
                               (int) XLENGTH(gx), REAL(gx), REAL(gw), wd, draw);
    if (wd) PutRNGstate();
    const char *nms[] = {"logm", "link", ""};
    SEXP out = PROTECT(mkNamed(VECSXP, nms));
    SET_VECTOR_ELT(out, 0, ScalarReal(v));
    SEXP lk = PROTECT(allocVector(REALSXP, 3));
    memcpy(REAL(lk), draw, sizeof(draw));
    SET_VECTOR_ELT(out, 1, lk);
    UNPROTECT(2);
    return out;
}

/* The counters of the exact link draw and of the mode search for m(S) since the last reset (LINK_STATS and
   MODE_STATS of the Python code): proposals, accepted draws, bound exceedances, the largest excess of a proposal
   over its bound, the orders whose mode was searched and the fallbacks to the robust mode search. With reset, the
   counters are set to zero after they are read. */
SEXP C_sampler_stats(SEXP reset)
{
    double l[4], m[2];
    int rs = asLogical(reset);
    link_draw_stats(l, rs);
    mode_search_stats(m, rs);
    const char *nms[] = {"proposals", "accepted", "exceed", "max_excess", "orders", "fallback", ""};
    SEXP out = PROTECT(mkNamed(REALSXP, nms));
    double *o = REAL(out);
    for (int i = 0; i < 4; i++) o[i] = l[i];
    o[4] = m[0];
    o[5] = m[1];
    UNPROTECT(1);
    return out;
}

static const R_CallMethodDef CallEntries[] = {
    {"C_q_matrix", (DL_FUNC) &C_q_matrix, 2},
    {"C_rotated_sq", (DL_FUNC) &C_rotated_sq, 3},
    {"C_spectral_loglik", (DL_FUNC) &C_spectral_loglik, 2},
    {"C_chol_complete", (DL_FUNC) &C_chol_complete, 3},
    {"C_dlr_sweep", (DL_FUNC) &C_dlr_sweep, 12},
    {"C_cluster_logmarg", (DL_FUNC) &C_cluster_logmarg, 9},
    {"C_sampler_stats", (DL_FUNC) &C_sampler_stats, 1},
    {NULL, NULL, 0}
};

void R_init_structured(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
