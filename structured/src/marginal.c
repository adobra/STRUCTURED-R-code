/*
 * marginal.c -- the marginal likelihood of a component with its link integrated out (Eq. (19)):
 *
 *   m(S) = sum_{m=1}^{p-1} p(m) int_0^Inf int_0^Inf prod_{w in S} SN(X_w; M, Omega, a I + b Omega^m)^beta
 *                                             exp(-a) exp(-b) da db,
 *
 * with a, b ~ Exp(1), p(m) proportional to rho^m, and beta the inverse temperature (parallel tempering).
 * Given Omega = U diag(lam) U', the integrand depends on the matrices of S only through
 * W = sum_w (U'R_w U) o (U'R_w U) (Eq. (12)), so one evaluation costs O(p^2).
 *
 * Numerical integration ("Computing m(S)" in Section S4.2 of the Supplementary Material), in (u, v) = (log a, log b):
 *   1. evaluate the integrand on a coarse 7 x 11 grid, u in [-9, 3], v in [-5, 5], for every order m;
 *      orders whose maximum is more than `prune` log units below the best are integrated on the grid;
 *   2. for the other orders, locate the mode by Newton iterations with finite-difference derivatives; for an order
 *      whose iterations do not end at a mode (they can cycle between two points where the Hessian is nearly
 *      singular), the mode is located again by robust_mode (a finer grid, then Levenberg-Marquardt Newton steps
 *      with backtracking); where the iterations converge, robust_mode is not used;
 *   3. integrate with a ngh x ngh Gauss-Hermite rule for the Gaussian with that mode and covariance
 *      1.44 (-H)^{-1}, as E_phi[f / phi].
 * With want_draw = 1, a link (a, b, m) is also drawn exactly from its conditional distribution, by rejection
 * sampling (draw_link_rejection below, the port of Spec.draw_link_rejection of the Python code; Step 5 of
 * Section S4.2): the accepted draw does not depend on the accuracy of the quadrature.
 */
#include <stdlib.h>
#include <string.h>
#include "structured.h"
#ifndef STANDALONE_TEST
#include <R_ext/Error.h>
#endif

typedef struct {
    int p, K;
    const double *lam, *W;
    double n, beta, q;
    double *lpow;            /* lpow[k * p + i] = lam_i^(k+1), k = 0..K-1 */
    double *eta;
} Integrand;

/* log of the integrand in (u, v) for the order m = k + 1 (Exp(1) priors and the Jacobian a b included). */
static double log_integrand(Integrand *F, double u, double v, int k)
{
    int p = F->p;
    double a = exp(u), b = exp(v);
    const double *lp = F->lpow + (size_t) k * p;
    for (int i = 0; i < p; i++) F->eta[i] = a + b * lp[i];
    double ld = logdetQ_spectral(p, F->lam, F->eta);
    double ll;
    if (ld == -INFINITY) ll = -INFINITY;
    else {
        double quad = 0.0;
        for (int j = 0; j < p; j++)
            for (int i = 0; i < p; i++) quad += F->lam[i] * F->W[i + j * p] * F->eta[j];
        ll = -0.5 * F->n * F->q * LOG2PI + 0.5 * F->n * ld - 0.5 * quad;
    }
    if (F->beta != 1.0) ll *= F->beta;
    return ll - a - b + u + v;
}

static double logsumexp(int n, const double *x)
{
    double m = -INFINITY, s = 0.0;
    for (int i = 0; i < n; i++) if (x[i] > m) m = x[i];
    if (!isfinite(m)) return -INFINITY;
    for (int i = 0; i < n; i++) s += exp(x[i] - m);
    return m + log(s);
}

/* Draw an index from probabilities proportional to w (as numpy's Generator.choice: one uniform). */
static int draw_index(int n, const double *w)
{
    double tot = 0.0, c = 0.0, u;
    for (int i = 0; i < n; i++) tot += w[i];
    u = rng_unif();
    for (int i = 0; i < n; i++) {
        c += w[i] / tot;
        if (c > u) return i;
    }
    return n - 1;
}

static double clip(double x, double lo, double hi) { return x < lo ? lo : (x > hi ? hi : x); }

/* Eigen-decomposition of the symmetric 2 x 2 matrix [[a, c], [c, d]]: values ev[0] <= ev[1] and the
   eigenvectors as the columns of V (column-major). */
static void eig2(double a, double c, double d, double *ev, double *V)
{
    double tr = 0.5 * (a + d), df = 0.5 * (a - d), r = sqrt(df * df + c * c);
    ev[0] = tr - r;
    ev[1] = tr + r;
    if (c == 0.0) {
        if (a <= d) { V[0] = 1; V[1] = 0; V[2] = 0; V[3] = 1; }
        else        { V[0] = 0; V[1] = 1; V[2] = 1; V[3] = 0; }
        return;
    }
    double x = ev[0] - d, y = c, nr = sqrt(x * x + y * y);   /* (A - ev0 I) [x, y]' = 0 */
    V[0] = x / nr; V[1] = y / nr;
    V[2] = -V[1];  V[3] = V[0];
}

/* ---- exact draw of the link by rejection sampling -------------------------------------------------------
 *
 * Target (unnormalized), for the orders k and x = (u, v) = (log a, log b):  pi(k, x) = p(m_k) exp{F_k(x)}, with
 * F_k = log_integrand (likelihood^beta x Exp(1) priors x Jacobian e^{u + v}).
 * For every order k considered, g_k is a mixture of three bivariate t densities (4 degrees of freedom):
 *   0.4 t(mode, 1.5 x the curvature-based scale)            (the Laplace component),
 *   0.4 t(mu, 1.5 x chol(Sigma))                              (the moment component),
 *   0.2 t(mu, 4.5 x chol(Sigma))                              (the defensive component),
 * where mu and Sigma are the posterior mean and covariance estimated by importance sampling (256 points) from a
 * t at the mode with twice the Laplace scale, and s_k >= sup_x {F_k(x) - log g_k(x)} + 0.05 is found by search on
 * grids, along the two ridges of F_k (log b -> -inf and log a -> -inf, ridge_profile) and by Newton refinement.
 * Proposal: k with probability proportional to p(m_k) e^{s_k}, then x ~ g_k; accept
 * with probability exp{F_k(x) - log g_k(x) - s_k}. The orders considered are the kept orders whose quadrature weight
 * is within 30 log units of the largest. If a proposal exceeds its bound, the bound is raised and the draw restarted
 * (counted in link_stats[2], with the largest excess in link_max_excess; see link_draw_stats). The function
 * reproduces Spec.draw_link_rejection of the Python code: fed the same random numbers, both return the same draw
 * (dev/test_c_against_python.py).
 */
#define T_DF       4.0                  /* degrees of freedom of the t components                         */
#define T_INFL     (1.5 / 1.2)          /* Laplace component: 1.5 x the scale (Lc already carries 1.2)     */
#define M_INFL     1.5                  /* moment component: 1.5 x chol of the importance-sampling covariance */
#define W_INFL     3.0                  /* defensive component: 3 x the moment component                    */
#define N_IS       256                  /* importance-sampling points per order                              */
#define LINK_TAIL  30.0
#define LINK_MARGIN 0.05
#define MAX_TRIES  100000
static const double MIX_W[3] = {0.4, 0.4, 0.2};

static long link_stats[3];              /* proposals, acceptances, bound exceedances (since the last reset) */
static double link_max_excess = 0.0;    /* the largest excess of a proposal over its bound (since the last reset) */
void link_draw_stats(double *out, int reset)
{
    for (int i = 0; i < 3; i++) { out[i] = (double) link_stats[i]; if (reset) link_stats[i] = 0; }
    out[3] = link_max_excess;
    if (reset) link_max_excess = 0.0;
}

typedef struct { double loc[2], L[4], Li[4], ld; } TComp;   /* x = loc + L z; L column-major, Li = L^{-1} */

static void tcomp_set(TComp *c, const double *loc, const double *L, double scale)
{
    c->loc[0] = loc[0]; c->loc[1] = loc[1];
    for (int i = 0; i < 4; i++) c->L[i] = L[i] * scale;
    double det = c->L[0] * c->L[3] - c->L[2] * c->L[1];
    c->Li[0] = c->L[3] / det; c->Li[1] = -c->L[1] / det; c->Li[2] = -c->L[2] / det; c->Li[3] = c->L[0] / det;
    c->ld = log(fabs(det));
}

static double log_t(const TComp *c, double u, double v)
{
    static double cst = 0.0;
    static int init = 0;
    if (!init) { cst = lgamma(0.5 * (T_DF + 2)) - lgamma(0.5 * T_DF) - log(T_DF) - (LOG2PI - log(2.0)); init = 1; }
    double d0 = u - c->loc[0], d1 = v - c->loc[1];
    double z0 = c->Li[0] * d0 + c->Li[2] * d1, z1 = c->Li[1] * d0 + c->Li[3] * d1;
    return cst - c->ld - 0.5 * (T_DF + 2) * log1p((z0 * z0 + z1 * z1) / T_DF);
}

static double log_g(const TComp *c, double u, double v)     /* c: the three components of one order */
{
    double t[3], m = -INFINITY, s = 0.0;
    for (int j = 0; j < 3; j++) { t[j] = log(MIX_W[j]) + log_t(c + j, u, v); if (t[j] > m) m = t[j]; }
    for (int j = 0; j < 3; j++) s += exp(t[j] - m);
    return m + log(s);
}

static double Fk(Integrand *F, double u, double v, int k)
{
    double f = log_integrand(F, u, v, k);
    return isfinite(f) ? f : -INFINITY;
}

static double chisq4(void) { double e1 = rng_exp(), e2 = rng_exp(); return 2.0 * (e1 + e2); }

static long mode_stats[2];              /* orders whose mode was searched, fallbacks to robust_mode */
void mode_search_stats(double *out, int reset)
{
    for (int i = 0; i < 2; i++) { out[i] = (double) mode_stats[i]; if (reset) mode_stats[i] = 0; }
}

/* Finite-difference gradient and Hessian of Fk at (u, v) (step h, the 9-point stencil of cluster_logmarg). */
static void grad_hess_k(Integrand *F, int k, double u, double v, double h, double *g, double *Hm)
{
    const double st[9][2] = {{0, 0}, {h, 0}, {-h, 0}, {0, h}, {0, -h}, {h, h}, {-h, -h}, {h, -h}, {-h, h}};
    double Fv[9];
    for (int s = 0; s < 9; s++) Fv[s] = Fk(F, u + st[s][0], v + st[s][1], k);
    g[0] = (Fv[1] - Fv[2]) / (2 * h); g[1] = (Fv[3] - Fv[4]) / (2 * h);
    double huv = (Fv[5] + Fv[6] - Fv[7] - Fv[8]) / (4 * h * h);
    Hm[0] = (Fv[1] - 2 * Fv[0] + Fv[2]) / (h * h); Hm[1] = huv; Hm[2] = huv; Hm[3] = (Fv[3] - 2 * Fv[0] + Fv[4]) / (h * h);
}

/* Mode of the log integrand of order k, for the orders whose Newton iterations in cluster_logmarg do not reach one
   (Spec._robust_mode of the Python code): the best of x and of a grid of spacing 0.5 over u in [-14, 6], v in [-15, 12]
   (u outer, v inner; the first maximum, x only if strictly better), then Newton steps in which the Hessian is shifted
   to be negative definite where it is not (Levenberg-Marquardt), with backtracking, so that Fk increases at every
   step. On return x is the mode and Hr the Hessian there. */
static void robust_mode(Integrand *F, int k, double *x, double *Hr)
{
    const double h = 1e-3;
    double bu = 0.0, bv = 0.0, f = -INFINITY;
    int first = 1;
    for (int iu = 0; iu <= 40; iu++)
        for (int iv = 0; iv <= 54; iv++) {
            double u = -14.0 + 0.5 * iu, v = -15.0 + 0.5 * iv, fv = Fk(F, u, v, k);
            if (first || fv > f) { f = fv; bu = u; bv = v; first = 0; }
        }
    double f0 = Fk(F, x[0], x[1], k);
    if (f0 > f) { f = f0; bu = x[0]; bv = x[1]; }
    x[0] = bu; x[1] = bv;
    double g[2], H[4];
    for (int it = 0; it < 100; it++) {
        grad_hess_k(F, k, x[0], x[1], h, g, H);
        if (!(isfinite(g[0]) && isfinite(g[1]) && isfinite(H[0]) && isfinite(H[1]) && isfinite(H[3]))) break;
        double a = H[0], b = H[1], d = H[3];
        double top = 0.5 * (a + d) + sqrt(0.25 * (a - d) * (a - d) + b * b);   /* largest eigenvalue */
        if (top >= 0) { double sh = top + (fabs(top) > 1.0 ? fabs(top) : 1.0); a -= sh; d -= sh; }
        double det = a * d - b * b;
        double d0 = -(d * g[0] - b * g[1]) / det, d1 = -(-b * g[0] + a * g[1]) / det;
        double dm = fabs(d0) > fabs(d1) ? fabs(d0) : fabs(d1);
        double sc = 1.5 / (dm > 1e-300 ? dm : 1e-300);
        if (sc < 1.0) { d0 *= sc; d1 *= sc; }
        int moved = 0;
        double un = 0.0, vn = 0.0, fn = -INFINITY;
        for (int half = 0; half < 40; half++) {
            un = clip(x[0] + d0, -14.0, 6.0); vn = x[1] + d1;
            fn = Fk(F, un, vn, k);
            if (fn >= f) { moved = 1; break; }
            d0 *= 0.5; d1 *= 0.5;
        }
        if (!moved) break;
        double dx = fabs(un - x[0]) > fabs(vn - x[1]) ? fabs(un - x[0]) : fabs(vn - x[1]);
        x[0] = un; x[1] = vn; f = fn;
        if (dx < 1e-7) break;
    }
    grad_hess_k(F, k, x[0], x[1], h, g, Hr);
}

/* indices of the two largest finite-or-not values of G[0..n-1] (first occurrence on ties) */
static void top2(int n, const double *G, int *i1, int *i2)
{
    int a = 0;
    for (int i = 1; i < n; i++) if (G[i] > G[a]) a = i;
    int b = (a == 0) ? 1 : 0;
    for (int i = 0; i < n; i++) if (i != a && G[i] > G[b]) b = i;
    *i1 = a; *i2 = b;
}

/* log(pi_k / g_k) at (u, v), -inf where not finite */
static double ratio_k(Integrand *F, const TComp *c, int k, double u, double v)
{
    double g = Fk(F, u, v, k) - log_g(c, u, v);
    return isfinite(g) ? g : -INFINITY;
}

/* Profile of log(pi_k / g_k) along a ridge of the integrand, for all the orders together (Spec._ridge_profiles of the
   Python code): ax = 1, slices log b = c (b -> 0, the likelihood no longer depends on b); ax = 0, slices log a = c
   (a -> 0). The slices are c = floor(min over the orders of the Laplace centre) - 1, - 2, ... down to lo; on each, the
   other coordinate is optimized by Newton steps with backtracking (at most 15 iterations, kept in [flo, fhi]) from its
   value at the Laplace centre of the order. On return *P (nk x J x 2) and *G (nk x J) hold the points and the values;
   returns J (0: nothing allocated). */
static int ridge_profile(Integrand *F, int nk, const int *ks, const TComp *comp, int ax, double lo, double flo,
                         double fhi, double **Pout, double **Gout)
{
    double mn = INFINITY;
    for (int r = 0; r < nk; r++) if (comp[3 * r].loc[ax] < mn) mn = comp[3 * r].loc[ax];
    double start = floor(mn) - 1.0;
    double len = ceil(start - lo + 1e-9);                      /* np.arange(start, lo - 1e-9, -1.0) */
    int J = len > 0 ? (int) len : 0;
    if (J == 0) return 0;
    const int fr = 1 - ax, n = nk * J;
    const double h = 1e-4;
    double *x = (double *) malloc(sizeof(double) * n), *g0 = (double *) malloc(sizeof(double) * n);
    double *stp = (double *) malloc(sizeof(double) * n);
    int *mv = (int *) malloc(sizeof(int) * n);
#define RATIO(i, xf) (ax == 1 ? ratio_k(F, comp + 3 * ((i) / J), ks[(i) / J], (xf), start - (i) % J) \
                              : ratio_k(F, comp + 3 * ((i) / J), ks[(i) / J], start - (i) % J, (xf)))
    for (int i = 0; i < n; i++) { x[i] = comp[3 * (i / J)].loc[fr]; g0[i] = RATIO(i, x[i]); }
    for (int it = 0; it < 15; it++) {
        for (int i = 0; i < n; i++) {
            double gp = RATIO(i, x[i] + h), gm = RATIO(i, x[i] - h);
            double d1 = (gp - gm) / (2 * h), d2 = (gp - 2 * g0[i] + gm) / (h * h);
            int good = isfinite(d1) && isfinite(d2);
            double st;
            if (good && d2 < 0) st = -d1 / d2;
            else { double dd = good ? d1 : 0.0; st = 0.5 * (dd > 0 ? 1.0 : (dd < 0 ? -1.0 : 0.0)); }
            stp[i] = clip(st, -1.0, 1.0);
            mv[i] = 0;
        }
        for (int half = 0; half < 8; half++) {
            int all = 1;
            for (int i = 0; i < n; i++) {
                if (mv[i]) continue;
                double xn = clip(x[i] + stp[i], flo, fhi), gn = RATIO(i, xn);
                if (isfinite(gn) && gn >= g0[i]) { x[i] = xn; g0[i] = gn; mv[i] = 1; }
            }
            for (int i = 0; i < n; i++) if (!mv[i]) all = 0;
            if (all) break;
            for (int i = 0; i < n; i++) if (!mv[i]) stp[i] *= 0.5;
        }
        double mx = 0.0;
        for (int i = 0; i < n; i++) if (mv[i] && fabs(stp[i]) > mx) mx = fabs(stp[i]);
        if (mx < 1e-6) break;
    }
#undef RATIO
    double *P = (double *) malloc(sizeof(double) * 2 * n);
    for (int i = 0; i < n; i++) {
        double c = start - i % J;
        P[2 * i] = ax == 1 ? x[i] : c;
        P[2 * i + 1] = ax == 1 ? c : x[i];
    }
    *Pout = P; *Gout = g0;
    free(x); free(stp); free(mv);
    return J;
}

/* the proposal (three t components per order) and the bounds s_k; see the comment above */
static void link_proposal_bounds(Integrand *F, int nk, const int *ks, const double *x, const double *Lc, TComp *comp,
                                 double *s)
{
    double *Xis = (double *) malloc(sizeof(double) * 2 * N_IS * nk), *Fis = (double *) malloc(sizeof(double) * N_IS * nk);
    double *Z = (double *) malloc(sizeof(double) * 2 * N_IS * nk), *lw = (double *) malloc(sizeof(double) * N_IS);
    /* importance sampling from a t at the mode with twice the Laplace scale (normals first, then chi-squares, as
       numpy evaluates  standard_normal((K, N, 2)) / sqrt(chisquare(4, (K, N, 1)) / 4)) */
    for (int i = 0; i < 2 * N_IS * nk; i++) Z[i] = rng_norm();
    for (int i = 0; i < N_IS * nk; i++) {
        double sc = sqrt(chisq4() / T_DF);
        Z[2 * i] /= sc; Z[2 * i + 1] /= sc;
    }
    for (int r = 0; r < nk; r++) {
        TComp wide;
        tcomp_set(comp + 3 * r, x + 2 * r, Lc + 4 * r, T_INFL);
        tcomp_set(&wide, x + 2 * r, Lc + 4 * r, 2.0 * T_INFL);
        double lmax = -INFINITY;
        for (int n = 0; n < N_IS; n++) {
            const double *z = Z + 2 * (r * N_IS + n);
            double *X = Xis + 2 * (r * N_IS + n);
            X[0] = wide.loc[0] + wide.L[0] * z[0] + wide.L[2] * z[1];
            X[1] = wide.loc[1] + wide.L[1] * z[0] + wide.L[3] * z[1];
            Fis[r * N_IS + n] = Fk(F, X[0], X[1], ks[r]);
            lw[n] = Fis[r * N_IS + n] - log_t(&wide, X[0], X[1]);
            if (lw[n] > lmax) lmax = lw[n];
        }
        double loc2[2] = {x[2 * r], x[2 * r + 1]}, L2[4];
        for (int i = 0; i < 4; i++) L2[i] = Lc[4 * r + i] * T_INFL;
        if (isfinite(lmax)) {
            double sw = 0.0, sw2 = 0.0, mu[2] = {0.0, 0.0}, S[3] = {0.0, 0.0, 0.0};
            for (int n = 0; n < N_IS; n++) { lw[n] = exp(lw[n] - lmax); sw += lw[n]; }
            for (int n = 0; n < N_IS; n++) {
                lw[n] /= sw; sw2 += lw[n] * lw[n];
                mu[0] += lw[n] * Xis[2 * (r * N_IS + n)]; mu[1] += lw[n] * Xis[2 * (r * N_IS + n) + 1];
            }
            if (1.0 / sw2 >= 10) {                                /* enough effective points */
                for (int n = 0; n < N_IS; n++) {
                    double d0 = Xis[2 * (r * N_IS + n)] - mu[0], d1 = Xis[2 * (r * N_IS + n) + 1] - mu[1];
                    S[0] += lw[n] * d0 * d0; S[1] += lw[n] * d0 * d1; S[2] += lw[n] * d1 * d1;
                }
                S[0] += 1e-8; S[2] += 1e-8;
                if (S[0] > 0) {
                    double l00 = sqrt(S[0]), l10 = S[1] / l00, r11 = S[2] - l10 * l10;
                    if (r11 > 0) {
                        L2[0] = l00 * M_INFL; L2[1] = l10 * M_INFL; L2[2] = 0.0; L2[3] = sqrt(r11) * M_INFL;
                        loc2[0] = mu[0]; loc2[1] = mu[1];
                    }
                }
            }
        }
        tcomp_set(comp + 3 * r + 1, loc2, L2, 1.0);
        tcomp_set(comp + 3 * r + 2, loc2, L2, W_INFL);
    }

    /* the bounds: search on grids in the coordinates of the three components (|z_i| <= 8, spacing 1), on a wide grid
       in (u, v), at the importance-sampling points and along the two ridges of the integrand (ridge_profile), then
       Newton refinement with backtracking from the two best points of each of these six sets and the two best points
       overall */
    double *Pv = NULL, *Gv = NULL, *Pu = NULL, *Gu = NULL;
    const int Jv = ridge_profile(F, nk, ks, comp, 1, -14.0, -24.0, 8.0, &Pv, &Gv);
    const int Ju = ridge_profile(F, nk, ks, comp, 0, -24.0, -14.0, 12.0, &Pu, &Gu);
    const int ngz = 17 * 17, nbox = 33 * 27, nfix = 3 * ngz + nbox + N_IS, Jt = Jv + Ju, npt = nfix + Jt;
    const int NS = 10 + (Jt < 2 ? Jt : 2) + 2;
    const int sb[7] = {0, ngz, 2 * ngz, 3 * ngz, 3 * ngz + nbox, nfix, npt};
    double *P = (double *) malloc(sizeof(double) * 2 * npt), *G = (double *) malloc(sizeof(double) * npt);
    double *xs = (double *) malloc(sizeof(double) * 2 * NS * nk), *best = (double *) malloc(sizeof(double) * NS * nk);
    double *stp = (double *) malloc(sizeof(double) * 2 * NS * nk);
    int *active = (int *) malloc(sizeof(int) * NS * nk), *moved = (int *) malloc(sizeof(int) * NS * nk);
    for (int r = 0; r < nk; r++) {
        const TComp *c = comp + 3 * r;
        int q = 0;
        for (int j = 0; j < 3; j++)
            for (int a = 0; a < 17; a++)
                for (int b = 0; b < 17; b++, q++) {
                    double z0 = -8.0 + a, z1 = -8.0 + b;
                    P[2 * q] = c[j].loc[0] + c[j].L[0] * z0 + c[j].L[2] * z1;
                    P[2 * q + 1] = c[j].loc[1] + c[j].L[1] * z0 + c[j].L[3] * z1;
                }
        for (int a = 0; a < 33; a++)
            for (int b = 0; b < 27; b++, q++) { P[2 * q] = -24.0 + a; P[2 * q + 1] = -14.0 + b; }
        for (int n = 0; n < N_IS; n++, q++) { P[2 * q] = Xis[2 * (r * N_IS + n)]; P[2 * q + 1] = Xis[2 * (r * N_IS + n) + 1]; }
        for (int i = 0; i < nfix; i++) {
            double f = i < 3 * ngz + nbox ? Fk(F, P[2 * i], P[2 * i + 1], ks[r]) : Fis[r * N_IS + i - 3 * ngz - nbox];
            double gv = f - log_g(c, P[2 * i], P[2 * i + 1]);
            G[i] = isfinite(gv) ? gv : -INFINITY;
        }
        for (int j = 0; j < Jt; j++, q++) {                     /* the ridge profiles: log b slices, then log a slices */
            const double *pp = j < Jv ? Pv + 2 * (r * Jv + j) : Pu + 2 * (r * Ju + j - Jv);
            P[2 * q] = pp[0]; P[2 * q + 1] = pp[1];
            G[q] = j < Jv ? Gv[r * Jv + j] : Gu[r * Ju + j - Jv];
        }
        int idx[14], ni = 0;
        for (int t = 0; t < 6; t++) {
            int nt = sb[t + 1] - sb[t];
            if (nt >= 2) {
                top2(nt, G + sb[t], idx + ni, idx + ni + 1);
                idx[ni] += sb[t]; idx[ni + 1] += sb[t]; ni += 2;
            } else if (nt == 1) idx[ni++] = sb[t];
        }
        top2(npt, G, idx + ni, idx + ni + 1);
        for (int j = 0; j < NS; j++) {
            xs[2 * (r * NS + j)] = P[2 * idx[j]]; xs[2 * (r * NS + j) + 1] = P[2 * idx[j] + 1];
            best[r * NS + j] = G[idx[j]];
            active[r * NS + j] = isfinite(G[idx[j]]);
        }
    }
    const double h = 1e-4;
    const double st[9][2] = {{0, 0}, {h, 0}, {-h, 0}, {0, h}, {0, -h}, {h, h}, {-h, -h}, {h, -h}, {-h, h}};
    for (int it = 0; it < 30; it++) {
        int any = 0;
        for (int i = 0; i < NS * nk; i++) any |= active[i];
        if (!any) break;
        for (int i = 0; i < NS * nk; i++) {
            int r = i / NS;
            double *xi = xs + 2 * i, Fv[9];
            stp[2 * i] = stp[2 * i + 1] = 0.0;
            moved[i] = 0;
            if (!active[i]) continue;
            for (int t = 0; t < 9; t++) {
                double u = xi[0] + st[t][0], v = xi[1] + st[t][1];
                Fv[t] = Fk(F, u, v, ks[r]) - log_g(comp + 3 * r, u, v);
            }
            double g0 = (Fv[1] - Fv[2]) / (2 * h), g1 = (Fv[3] - Fv[4]) / (2 * h);
            double huv = (Fv[5] + Fv[6] - Fv[7] - Fv[8]) / (4 * h * h);
            double huu = (Fv[1] - 2 * Fv[0] + Fv[2]) / (h * h), hvv = (Fv[3] - 2 * Fv[0] + Fv[4]) / (h * h);
            double s0 = 0.0, s1 = 0.0;
            if (isfinite(huu) && isfinite(hvv) && isfinite(huv) && isfinite(g0) && isfinite(g1)) {
                double det = huu * hvv - huv * huv;
                if (huu + hvv < 0 && det > 0) {                   /* negative definite: Newton step */
                    s0 = -(hvv * g0 - huv * g1) / det;
                    s1 = -(-huv * g0 + huu * g1) / det;
                } else {                                          /* short gradient step */
                    double mx = fabs(g0) > fabs(g1) ? fabs(g0) : fabs(g1);
                    if (mx < 1.0) mx = 1.0;
                    s0 = 0.1 * g0 / mx; s1 = 0.1 * g1 / mx;
                }
            }
            stp[2 * i] = clip(s0, -0.5, 0.5); stp[2 * i + 1] = clip(s1, -0.5, 0.5);
        }
        for (int half = 0; half < 6; half++) {                    /* backtracking: halve the step until it improves */
            int left = 0;
            for (int i = 0; i < NS * nk; i++) left |= active[i] && !moved[i];
            if (!left) break;
            for (int i = 0; i < NS * nk; i++) {
                if (active[i] && !moved[i]) {
                    int r = i / NS;
                    double u = xs[2 * i] + stp[2 * i], v = xs[2 * i + 1] + stp[2 * i + 1];
                    double fn = Fk(F, u, v, ks[r]) - log_g(comp + 3 * r, u, v);
                    if (isfinite(fn) && fn >= best[i]) { xs[2 * i] = u; xs[2 * i + 1] = v; best[i] = fn; moved[i] = 1; }
                }
                stp[2 * i] *= 0.5; stp[2 * i + 1] *= 0.5;
            }
        }
        for (int i = 0; i < NS * nk; i++) {
            double m = fabs(2.0 * stp[2 * i]) > fabs(2.0 * stp[2 * i + 1]) ? fabs(2.0 * stp[2 * i]) : fabs(2.0 * stp[2 * i + 1]);
            active[i] = moved[i] && m * 32 > 1e-7;
        }
    }
    for (int r = 0; r < nk; r++) {
        double m = -INFINITY;
        for (int j = 0; j < NS; j++) if (best[r * NS + j] > m) m = best[r * NS + j];
        s[r] = m + LINK_MARGIN;
    }
    free(Xis); free(Fis); free(Z); free(lw); free(P); free(G); free(xs); free(best); free(stp); free(active); free(moved);
    free(Pv); free(Gv); free(Pu); free(Gu);
}

/* the draw: keep[0..nkeep-1] are the kept orders (ascending), x and Lc their modes and Gauss-Hermite scales, tot the
   log quadrature weights log p(m_k) + log Z_k of all orders */
static void draw_link_rejection(Integrand *F, int nkeep, const int *keep, const double *x, const double *Lc,
                                const double *tot, const double *logpm, double *draw)
{
    double tmax = -INFINITY;
    for (int k = 0; k < F->K; k++) if (tot[k] > tmax) tmax = tot[k];
    int nk = 0, *ks = (int *) malloc(sizeof(int) * nkeep);
    double *xk = (double *) malloc(sizeof(double) * 2 * nkeep), *Lk = (double *) malloc(sizeof(double) * 4 * nkeep);
    for (int r = 0; r < nkeep; r++)
        if (tot[keep[r]] >= tmax - LINK_TAIL) {
            ks[nk] = keep[r];
            xk[2 * nk] = x[2 * r]; xk[2 * nk + 1] = x[2 * r + 1];
            for (int i = 0; i < 4; i++) Lk[4 * nk + i] = Lc[4 * r + i];
            nk++;
        }
    TComp *comp = (TComp *) malloc(sizeof(TComp) * 3 * nk);
    double *s = (double *) malloc(sizeof(double) * nk), *qk = (double *) malloc(sizeof(double) * nk);
    link_proposal_bounds(F, nk, ks, xk, Lk, comp, s);
    for (;;) {
        double wmax = -INFINITY;
        for (int r = 0; r < nk; r++) if (logpm[ks[r]] + s[r] > wmax) wmax = logpm[ks[r]] + s[r];
        for (int r = 0; r < nk; r++) qk[r] = exp(logpm[ks[r]] + s[r] - wmax);
        int restart = 0;
        for (int t = 0; t < MAX_TRIES; t++) {
            int r = draw_index(nk, qk), j = draw_index(3, MIX_W);
            const TComp *c = comp + 3 * r + j;
            double z0 = rng_norm(), z1 = rng_norm();
            double sc = sqrt(chisq4() / T_DF);
            z0 /= sc; z1 /= sc;
            double u = c->loc[0] + c->L[0] * z0 + c->L[2] * z1, v = c->loc[1] + c->L[1] * z0 + c->L[3] * z1;
            double f = Fk(F, u, v, ks[r]);
            link_stats[0]++;
            if (!isfinite(f)) continue;
            double lr = f - log_g(comp + 3 * r, u, v) - s[r];
            if (lr > 0) {                                         /* the bound was exceeded: raise it, restart */
                link_stats[2]++;
                if (lr > link_max_excess) link_max_excess = lr;
                s[r] += lr + LINK_MARGIN;
                restart = 1;
                break;
            }
            if (log(rng_unif()) < lr) {
                link_stats[1]++;
                draw[0] = exp(u); draw[1] = exp(v); draw[2] = ks[r] + 1;
                free(ks); free(xk); free(Lk); free(comp); free(s); free(qk);
                return;
            }
        }
        if (!restart) {
#ifdef STANDALONE_TEST
            abort();
#else
            Rf_error("draw_link_rejection: no acceptance in %d proposals", MAX_TRIES);
#endif
        }
    }
}

double cluster_logmarg(int p, const double *lam, const double *W, double n, double beta,
                       const double *logpm, double prune, int ngh, const double *gx, const double *gw,
                       int want_draw, double *draw)
{
    int K = p - 1, nu = 7, nv = 11, ng = nu * nv;
    double uc[7], vc[11];
    for (int i = 0; i < nu; i++) uc[i] = -9.0 + 2.0 * i;            /* linspace(-9, 3, 7)  */
    for (int i = 0; i < nv; i++) vc[i] = -5.0 + 1.0 * i;            /* linspace(-5, 5, 11) */
    double du = 2.0, dv = 1.0;

    Integrand F;
    F.p = p; F.K = K; F.lam = lam; F.W = W; F.n = n; F.beta = beta; F.q = 0.5 * p * (p + 1);
    F.lpow = (double *) malloc(sizeof(double) * K * p);
    F.eta = (double *) malloc(sizeof(double) * p);
    for (int k = 0; k < K; k++)
        for (int i = 0; i < p; i++) F.lpow[k * p + i] = pow(lam[i], (double) (k + 1));

    /* 1. coarse grid (grid point g = iu * nv + iv, as numpy.meshgrid(indexing='ij').ravel()) */
    double *Fc = (double *) malloc(sizeof(double) * K * ng), *best = (double *) malloc(sizeof(double) * K);
    int *amax = (int *) malloc(sizeof(int) * K);
    double bmax = -INFINITY;
    for (int k = 0; k < K; k++) {
        double mx = -INFINITY;
        amax[k] = 0;
        for (int iu = 0; iu < nu; iu++)
            for (int iv = 0; iv < nv; iv++) {
                int g = iu * nv + iv;
                double f = log_integrand(&F, uc[iu], vc[iv], k);
                Fc[k * ng + g] = f;
                if (f > mx) { mx = f; amax[k] = g; }
            }
        best[k] = mx + logpm[k];
        if (best[k] > bmax) bmax = best[k];
    }
    int nkeep = 0, *keep = (int *) malloc(sizeof(int) * K);
    for (int k = 0; k < K; k++) if (best[k] >= bmax - prune) keep[nkeep++] = k;

    /* 2. Newton iterations from the best grid point of every kept order */
    double *x = (double *) malloc(sizeof(double) * 2 * nkeep), *H = (double *) malloc(sizeof(double) * 4 * nkeep);
    for (int r = 0; r < nkeep; r++) {
        int g = amax[keep[r]];
        x[2 * r] = uc[g / nv];
        x[2 * r + 1] = vc[g % nv];
    }
    const double h = 1e-3;
    const double st[9][2] = {{0, 0}, {h, 0}, {-h, 0}, {0, h}, {0, -h}, {h, h}, {-h, -h}, {h, -h}, {-h, h}};
    double *step = (double *) malloc(sizeof(double) * 2 * nkeep);
    for (int it = 0; it < 12; it++) {
        double smax = 0.0;
        int any_nan = 0;                                          /* as numpy: a NaN step never converges */
        for (int r = 0; r < nkeep; r++) {
            double Fv[9];
            for (int s = 0; s < 9; s++) Fv[s] = log_integrand(&F, x[2 * r] + st[s][0], x[2 * r + 1] + st[s][1], keep[r]);
            double g0 = (Fv[1] - Fv[2]) / (2 * h), g1 = (Fv[3] - Fv[4]) / (2 * h);
            double huu = (Fv[1] - 2 * Fv[0] + Fv[2]) / (h * h);
            double hvv = (Fv[3] - 2 * Fv[0] + Fv[4]) / (h * h);
            double huv = (Fv[5] + Fv[6] - Fv[7] - Fv[8]) / (4 * h * h);
            double *Hr = H + 4 * r;
            Hr[0] = huu; Hr[1] = huv; Hr[2] = huv; Hr[3] = hvv;
            double s0, s1, det = huu * hvv - huv * huv;
            int finite = isfinite(huu) && isfinite(hvv) && isfinite(huv);
            if (finite && huu + hvv < 0 && det > 0) {             /* negative definite: Newton step */
                s0 = -(hvv * g0 - huv * g1) / det;
                s1 = -(-huv * g0 + huu * g1) / det;
            } else {                                              /* gradient step */
                double a0 = isnan(g0) ? 0.0 : g0, a1 = isnan(g1) ? 0.0 : g1;
                s0 = clip(a0, -1, 1) * 0.5;
                s1 = clip(a1, -1, 1) * 0.5;
            }
            s0 = clip(s0, -1.5, 1.5);
            s1 = clip(s1, -1.5, 1.5);
            step[2 * r] = s0; step[2 * r + 1] = s1;
            if (isnan(s0) || isnan(s1)) any_nan = 1;
            if (fabs(s0) > smax) smax = fabs(s0);
            if (fabs(s1) > smax) smax = fabs(s1);
        }
        for (int r = 0; r < nkeep; r++) {
            x[2 * r] = clip(x[2 * r] + step[2 * r], -14.0, 6.0);
            x[2 * r + 1] += step[2 * r + 1];
        }
        if (!any_nan && smax < 1e-5) break;
    }
    /* orders whose iterations did not end at a mode: robust_mode (nothing changes where they converged) */
    mode_stats[0] += nkeep;
    for (int r = 0; r < nkeep; r++) {
        double *Hr = H + 4 * r;
        int nd = isfinite(Hr[0]) && isfinite(Hr[1]) && isfinite(Hr[3]) && Hr[0] + Hr[3] < 0
                 && Hr[0] * Hr[3] - Hr[1] * Hr[1] > 0;
        if (fabs(step[2 * r]) >= 1e-5 || fabs(step[2 * r + 1]) >= 1e-5 || !nd) {
            mode_stats[1]++;
            robust_mode(&F, keep[r], x + 2 * r, Hr);
        }
    }

    /* 3. Gauss-Hermite integration around the mode of every kept order */
    double *logZ = (double *) malloc(sizeof(double) * K), *Lc = (double *) malloc(sizeof(double) * 4 * nkeep);
    int nn = ngh * ngh;
    double *terms = (double *) malloc(sizeof(double) * (nn > 200 ? nn : 200));
    for (int k = 0; k < K; k++) logZ[k] = -INFINITY;
    for (int r = 0; r < nkeep; r++) {
        double *Hr = H + 4 * r, ev[2], V[4], *L = Lc + 4 * r;
        if (isfinite(Hr[0]) && isfinite(Hr[1]) && isfinite(Hr[3])) eig2(-Hr[0], -Hr[1], -Hr[3], ev, V);
        else { ev[0] = ev[1] = 1.0; V[0] = 1; V[1] = 0; V[2] = 0; V[3] = 1; }
        for (int j = 0; j < 2; j++) {                             /* signs: largest entry of each column > 0 */
            double c0 = V[2 * j], c1 = V[2 * j + 1];
            double sg = fabs(c0) >= fabs(c1) ? (c0 > 0) - (c0 < 0) : (c1 > 0) - (c1 < 0);
            V[2 * j] = c0 * sg; V[2 * j + 1] = c1 * sg;
        }
        for (int i = 0; i < 2; i++) if (ev[i] < 1e-2) ev[i] = 1e-2;
        double s0 = 1.2 / sqrt(ev[0]), s1 = 1.2 / sqrt(ev[1]);
        L[0] = V[0] * s0; L[1] = V[1] * s0; L[2] = V[2] * s1; L[3] = V[3] * s1;   /* Lc = V diag(s) */
        double logdet = log(fabs(L[0] * L[3] - L[2] * L[1]));
        for (int i = 0; i < ngh; i++)
            for (int j = 0; j < ngh; j++) {
                double z0 = gx[i], z1 = gx[j];
                double u = x[2 * r] + L[0] * z0 + L[2] * z1, v = x[2 * r + 1] + L[1] * z0 + L[3] * z1;
                double f = log_integrand(&F, u, v, keep[r]);
                double log_phi = -0.5 * (z0 * z0 + z1 * z1) - LOG2PI - logdet;
                terms[i * ngh + j] = f - log_phi + log(gw[i] * gw[j]);
            }
        logZ[keep[r]] = logsumexp(nn, terms);
    }
    for (int k = 0, r = 0; k < K; k++) {                         /* pruned orders: Riemann sum on the grid */
        if (r < nkeep && keep[r] == k) { r++; continue; }
        double mx = -INFINITY, s = 0.0;
        for (int g = 0; g < ng; g++) if (Fc[k * ng + g] > mx) mx = Fc[k * ng + g];
        if (isfinite(mx)) {
            for (int g = 0; g < ng; g++) s += exp(Fc[k * ng + g] - mx);
            logZ[k] = mx + log(s * du * dv);
        }
    }
    double *tot = (double *) malloc(sizeof(double) * K);
    for (int k = 0; k < K; k++) tot[k] = logpm[k] + logZ[k];
    double out = logsumexp(K, tot);

    if (want_draw) draw_link_rejection(&F, nkeep, keep, x, Lc, tot, logpm, draw);
    free(F.lpow); free(F.eta); free(Fc); free(best); free(amax); free(keep); free(x); free(H); free(step);
    free(logZ); free(Lc); free(terms); free(tot);
    return out;
}
