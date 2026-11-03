/*
 * marginal.c -- the marginal likelihood of a component with its link integrated out (Eq. 16):
 *
 *   m(S) = sum_{m=1}^{p-1} p(m) int_0^Inf int_0^Inf prod_{w in S} SN(X_w; M, Omega, a I + b Omega^m)^beta
 *                                             exp(-a) exp(-b) da db,
 *
 * with a, b ~ Exp(1), p(m) proportional to rho^m, and beta the inverse temperature (parallel tempering).
 * Given Omega = U diag(lam) U', the integrand depends on the matrices of S only through
 * W = sum_w (U'R_w U) o (U'R_w U) (Eq. 9), so one evaluation costs O(p^2).
 *
 * Numerical integration (Section S2.2 of the Supplementary Material), in (u, v) = (log a, log b):
 *   1. evaluate the integrand on a coarse 7 x 11 grid, u in [-9, 3], v in [-5, 5], for every order m;
 *      orders whose maximum is more than `prune` log units below the best are integrated on the grid;
 *   2. for the other orders, locate the mode by Newton iterations with finite-difference derivatives;
 *   3. integrate with a ngh x ngh Gauss-Hermite rule for the Gaussian with that mode and covariance
 *      1.44 (-H)^{-1}, as E_phi[f / phi].
 * With want_draw = 1, a link (a, b, m) is also drawn from its conditional distribution: m from the
 * weights of step 3, and (u, v) by sampling-importance-resampling from 200 draws of the Gaussian.
 */
#include <stdlib.h>
#include <string.h>
#include "structured.h"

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

    /* 3. Gauss-Hermite integration around the mode of every kept order */
    double *logZ = (double *) malloc(sizeof(double) * K), *Lc = (double *) malloc(sizeof(double) * 4 * nkeep);
    int nn = ngh * ngh;
    double *terms = (double *) malloc(sizeof(double) * (nn > 200 ? nn : 200));
    for (int k = 0; k < K; k++) logZ[k] = -INFINITY;
    for (int r = 0; r < nkeep; r++) {
        double *Hr = H + 4 * r, ev[2], V[4], *L = Lc + 4 * r;
        if (isfinite(Hr[0]) && isfinite(Hr[1]) && isfinite(Hr[3])) eig2(-Hr[0], -Hr[1], -Hr[3], ev, V);
        else { ev[0] = ev[1] = 1.0; V[0] = 1; V[1] = 0; V[2] = 0; V[3] = 1; }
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

    if (want_draw) {
        /* the order, among the kept orders, then (u, v) by sampling-importance-resampling */
        double *pk = (double *) malloc(sizeof(double) * nkeep), tmax = -INFINITY;
        for (int r = 0; r < nkeep; r++) if (tot[keep[r]] > tmax) tmax = tot[keep[r]];
        for (int r = 0; r < nkeep; r++) pk[r] = exp(tot[keep[r]] - tmax);
        int r = draw_index(nkeep, pk);
        double *L = Lc + 4 * r, *nu_ = (double *) malloc(sizeof(double) * 400);
        for (int s = 0; s < 200; s++) {
            double z0 = rng_norm(), z1 = rng_norm();
            double u = x[2 * r] + L[0] * z0 + L[2] * z1, v = x[2 * r + 1] + L[1] * z0 + L[3] * z1;
            nu_[2 * s] = u; nu_[2 * s + 1] = v;
            terms[s] = log_integrand(&F, u, v, keep[r]) + 0.5 * (z0 * z0 + z1 * z1);
        }
        double lmax = -INFINITY;
        for (int s = 0; s < 200; s++) if (terms[s] > lmax) lmax = terms[s];
        for (int s = 0; s < 200; s++) terms[s] = exp(terms[s] - lmax);
        int s = draw_index(200, terms);
        draw[0] = exp(nu_[2 * s]);
        draw[1] = exp(nu_[2 * s + 1]);
        draw[2] = keep[r] + 1;
        free(pk); free(nu_);
    }
    free(F.lpow); free(F.eta); free(Fc); free(best); free(amax); free(keep); free(x); free(H); free(step);
    free(logZ); free(Lc); free(terms); free(tot);
    return out;
}
