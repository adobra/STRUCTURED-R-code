#!/usr/bin/env python3
"""Check the C routines of the R package against the Python implementation (SimulationStudy-version1).

The C files are compiled stand-alone with dev/rng_stub.c, which replaces R's random number generator by
streams of uniform, normal and exponential numbers supplied here. A fake numpy Generator reads the same
streams, so that the C routines and the Python functions must give identical results (up to rounding).

Usage (from the folder STRUCTURED-R-code):  python3 dev/test_c_against_python.py
"""
import ctypes as ct
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.join(HERE, '..', '..', 'SimulationStudy-version1')
sys.path.insert(0, PY)
from structured import graphs as G                                      # noqa: E402
from structured.linalg import q_matrix, logdetQ_spectral, mat_power, simulate_sn  # noqa: E402
from structured.gwishart import CholGraph, dlr_sweep, rgwishart_akm     # noqa: E402
from structured import collapsed as C                                   # noqa: E402
from structured.components import _rotated_sq, StructuredRO, SNInd, MVGGM  # noqa: E402

SRC = os.path.join(HERE, '..', 'structured', 'src')
LIB = os.path.join(HERE, 'libstructured_test.so')
subprocess.check_call(['gcc', '-O2', '-shared', '-fPIC', '-DSTANDALONE_TEST', '-o', LIB,
                       os.path.join(SRC, 'linalg.c'), os.path.join(SRC, 'gwishart.c'), os.path.join(SRC, 'marginal.c'),
                       os.path.join(HERE, 'rng_stub.c'), '-l:liblapack.so.3', '-l:libblas.so.3', '-lm'])
lib = ct.CDLL(LIB)
dp = ct.POINTER(ct.c_double)
ip = ct.POINTER(ct.c_int)


def D(a):
    a = np.asfortranarray(np.asarray(a, dtype=np.float64))
    return a, a.ctypes.data_as(dp)


def I(a):
    a = np.asfortranarray(np.asarray(a, dtype=np.int32))
    return a, a.ctypes.data_as(ip)


class Streams:
    """The random numbers shared by C and Python."""
    def __init__(self, seed, n=200000):
        r = np.random.default_rng(seed)
        self.u, self.z, self.e = r.uniform(size=n), r.standard_normal(n), r.exponential(size=n)
        self.iu = self.iz = self.ie = 0

    def to_c(self):
        self._keep = [D(self.u), D(self.z), D(self.e)]
        lib.set_streams(self._keep[0][1], len(self.u), self._keep[1][1], len(self.z), self._keep[2][1], len(self.e))

    # numpy Generator interface used by the ported functions
    def uniform(self, size=None):
        if size is None:
            self.iu += 1
            return self.u[self.iu - 1]
        n = int(np.prod(size)); out = self.u[self.iu:self.iu + n].reshape(size); self.iu += n; return out

    def standard_normal(self, size=None):
        if size is None:
            self.iz += 1
            return self.z[self.iz - 1]
        n = int(np.prod(size)); out = self.z[self.iz:self.iz + n].reshape(size); self.iz += n; return out

    def exponential(self, scale=1.0):
        self.ie += 1
        return scale * self.e[self.ie - 1]

    def chisquare(self, df, size=None):
        # chi-square with 4 degrees of freedom as 2 (E1 + E2), as in the C code (two exponentials per draw)
        assert df == 4
        n = 1 if size is None else int(np.prod(size))
        e = self.e[self.ie:self.ie + 2 * n]; self.ie += 2 * n
        out = 2.0 * (e[0::2] + e[1::2])
        return float(out[0]) if size is None else out.reshape(size)

    def choice(self, n, p=None, size=None, replace=True):
        assert size is None and p is not None
        cdf = np.cumsum(p); cdf /= cdf[-1]
        return int(np.searchsorted(cdf, self.uniform(), side='right'))


def c_used():
    out = (ct.c_int * 3)()
    lib.used_streams(out)
    return list(out)


lib.cluster_logmarg.restype = ct.c_double
lib.logdetQ_spectral.restype = ct.c_double
lib.t_spectral_loglik.restype = ct.c_double
fails = []


def check(name, a, b, tol=1e-8):
    a, b = np.asarray(a, float), np.asarray(b, float)
    err = float(np.max(np.abs(a - b) / np.maximum(1.0, np.abs(b)))) if a.size else 0.0
    ok = err < tol and a.shape == b.shape
    print(f'  {"ok  " if ok else "FAIL"} {name}: max relative difference {err:.2e}')
    if not ok:
        fails.append(name)


rng = np.random.default_rng(7)
p = 6
adj = G.erdos_renyi(p, 8, rng)
Om = G.pd_precision(adj, rng, scale=0.3, min_eig=0.3, random_weights=True)
Ups = 0.7 * np.eye(p) + 1.3 * mat_power(Om, 2)

print('linear algebra')
Q = np.zeros((p * (p + 1) // 2,) * 2, order='F')
a1, p1 = D(Om); a2, p2 = D(Ups); aQ, pQ = D(Q)
lib.q_matrix(p, p1, p2, pQ)
check('q_matrix', aQ, q_matrix(Om, Ups))
lam, U = np.linalg.eigh(Om)
eta = 0.7 + 1.3 * lam ** 2
check('logdetQ_spectral', lib.logdetQ_spectral(p, D(lam)[1], D(eta)[1]), logdetQ_spectral(lam, eta))
Xs = np.array([G.pd_precision(adj, rng, scale=0.3, random_weights=True) - np.eye(p) for _ in range(5)])
Rall = np.concatenate([np.asfortranarray(x).ravel(order='F') for x in Xs])
ll_c = lib.t_spectral_loglik(p, D(Om)[1], 1, I([5])[1], D(Rall)[1], I([3])[1], D([0.7, 0.0, 1.3])[1])
ro = StructuredRO(adj, rng=np.random.default_rng(0))
W = _rotated_sq(Xs, U)
ro.n = 5
check('spectral log-likelihood (RO)', ll_c, ro._ll(lam, W, 0.7, 1.3, 2))

print('Cholesky completion')
cg = CholGraph(adj)
Phi = np.triu(rng.uniform(0.2, 1.0, (p, p))) + np.eye(p)
Phi_py = cg.complete(Phi.copy())
aP, pP = D(Phi.copy()); aA, pA = I(adj)
lib.chol_complete(p, pP, pA, 0)
check('chol_complete', aP, Phi_py)

print('cluster marginal likelihood m(S)')
gx, gw = np.polynomial.hermite_e.hermegauss(13)
gw = gw / math.sqrt(2 * math.pi)
for n_obs, beta in ((1, 1.0), (4, 1.0), (4, 0.6), (12, 0.83)):
    cfg = C.Config(p)
    sp = C.Spec(Om, cfg, beta)
    Mm = np.zeros((p, p))
    Xb = np.array([G.pd_precision(adj, rng, scale=0.4, random_weights=True) * rng.uniform(0.5, 2) for _ in range(n_obs)])
    Wn = sp.W(Xb, Mm)
    val_py = sp.marginal(Wn)
    draw = (ct.c_double * 3)()
    val_c = lib.cluster_logmarg(p, D(sp.lam)[1], D(Wn[0])[1], ct.c_double(Wn[1]), ct.c_double(beta), D(cfg.logpm)[1],
                                ct.c_double(cfg.prune), 13, D(gx)[1], D(gw)[1], 0, draw)
    check(f'log m(S), n = {n_obs}, beta = {beta}', val_c, val_py, tol=1e-7)
# exact draw of the links by rejection sampling: C and Python fed the same random numbers give the same draws
lib.link_draw_stats.restype = None
stats = (ct.c_double * 4)()
lib.link_draw_stats(stats, 1)
C.LINK_STATS.update(proposals=0, accepted=0, exceed=0, max_excess=0.0)
for n_obs, beta, scale in ((1, 1.0, 0.4), (3, 1.0, 0.4), (6, 0.7, 0.4), (20, 1.0, 0.4), (2, 1.0, 1.5)):
    cfg = C.Config(p)
    sp = C.Spec(Om, cfg, beta)
    Xb = np.array([G.pd_precision(adj, rng, scale=scale, random_weights=True) for _ in range(n_obs)])
    Wn = sp.W(Xb, np.zeros((p, p)))
    st = Streams(100 + n_obs, n=400_000); st.to_c()
    d_py, d_c = [], []
    for _ in range(25):
        d_py.append(sp.marginal(Wn, want_draw=True, rng=st)[1])
        draw = (ct.c_double * 3)()
        lib.cluster_logmarg(p, D(sp.lam)[1], D(Wn[0])[1], ct.c_double(Wn[1]), ct.c_double(beta), D(cfg.logpm)[1],
                            ct.c_double(cfg.prune), 13, D(gx)[1], D(gw)[1], 1, draw)
        d_c.append(list(draw))
    check(f'exact link draws (25), n = {n_obs}, beta = {beta}', np.array(d_c), np.array(d_py, float), tol=1e-7)
    print(f'      random numbers used: C {c_used()}, Python {[st.iu, st.iz, st.ie]}')
    if c_used() != [st.iu, st.iz, st.ie]:
        fails.append(f'link draw counts n = {n_obs}')
lib.link_draw_stats(stats, 1)
print(f'      C: {int(stats[0])} proposals, {int(stats[1])} accepted, {int(stats[2])} bound exceedances '
      f'(largest excess {stats[3]:.3g})')
if stats[2] > 0:
    fails.append('link draw: bound exceeded')
# the counters of the link draw (C_sampler_stats in the R package) equal those of the Python code (LINK_STATS)
check('counters of the link draw (proposals, accepted, exceedances, largest excess)', np.array(list(stats)),
      np.array([C.LINK_STATS[k] for k in ('proposals', 'accepted', 'exceed', 'max_excess')], float), tol=1e-12)
# orders whose Newton iterations do not end at a mode (the fallback search, robust_mode / Spec._robust_mode): small
# problems as in tests/geweke_collapsed.py (p = 4, path graph, links and data drawn from the prior), until five cases
lib.mode_search_stats.restype = None
p4 = 4
adj4 = np.zeros((p4, p4), int)
for i in range(p4 - 1):
    adj4[i, i + 1] = adj4[i + 1, i] = 1
cfg4 = C.Config(p4)
r4 = np.random.default_rng(3)
found = 0
for trial in range(5000):
    K4 = rgwishart_akm(adj4, 3.0, r4)
    Om4 = K4 / K4[0, 0]
    a4, b4, m4 = r4.exponential(), r4.exponential(), int(r4.integers(1, p4))
    Xb = simulate_sn(Om4, a4 * np.eye(p4) + b4 * mat_power(Om4, m4), int(r4.integers(1, 6)), r4)
    sp = C.Spec(Om4, cfg4, 1.0)
    Wn = sp.W(Xb, np.zeros((p4, p4)))
    or0, fb0 = C.MODE_STATS['orders'], C.MODE_STATS['fallback']
    val_py = sp.marginal(Wn)
    if C.MODE_STATS['fallback'] == fb0:
        continue
    cnt_py = np.array([C.MODE_STATS['orders'] - or0, C.MODE_STATS['fallback'] - fb0], float)
    cnt = (ct.c_double * 2)()
    lib.mode_search_stats(cnt, 1)
    draw = (ct.c_double * 3)()
    val_c = lib.cluster_logmarg(p4, D(sp.lam)[1], D(Wn[0])[1], ct.c_double(Wn[1]), ct.c_double(1.0), D(cfg4.logpm)[1],
                                ct.c_double(cfg4.prune), 13, D(gx)[1], D(gw)[1], 0, draw)
    lib.mode_search_stats(cnt, 1)
    found += 1
    check(f'log m(S) with the fallback mode search, case {found} (C fallbacks: {int(cnt[1])})', val_c, val_py, tol=1e-7)
    check(f'counters of the mode search (orders, fallbacks), case {found}', np.array(list(cnt)), cnt_py, tol=1e-12)
    if found == 5:
        break
if found < 5:
    print(f'  FAIL only {found} cases with the fallback mode search were found')
    fails.append('fallback cases')
# distribution of the drawn links: C and Python with independent random numbers (2,000 draws each)
cfg = C.Config(p)
sp = C.Spec(Om, cfg, 1.0)
Xb = np.array([G.pd_precision(adj, rng, scale=0.4, random_weights=True) for _ in range(3)])
Wn = sp.W(Xb, np.zeros((p, p)))
st = Streams(11, n=6_000_000); st.to_c()     # about 2,600 normals and exponentials per draw
dc = []
for _ in range(2000):
    draw = (ct.c_double * 3)()
    lib.cluster_logmarg(p, D(sp.lam)[1], D(Wn[0])[1], ct.c_double(Wn[1]), ct.c_double(1.0), D(cfg.logpm)[1],
                        ct.c_double(cfg.prune), 13, D(gx)[1], D(gw)[1], 1, draw)
    dc.append(list(draw))
dc = np.array(dc)
prng = np.random.default_rng(12)
dp_ = np.array([sp.marginal(Wn, want_draw=True, rng=prng)[1] for _ in range(2000)])
for j, nm in enumerate(('log a', 'log b')):
    mc, mp_ = np.mean(np.log(dc[:, j])), np.mean(np.log(dp_[:, j]))
    se = math.sqrt(np.var(np.log(dc[:, j])) / 2000 + np.var(np.log(dp_[:, j])) / 2000)
    z = abs(mc - mp_) / se
    print(f'  {"ok  " if z < 3.5 else "FAIL"} drawn {nm}: C mean {mc:.3f}, Python mean {mp_:.3f}, |z| = {z:.2f}')
    if z >= 3.5:
        fails.append('draw ' + nm)
for m in sorted(set(dc[:, 2]) | set(dp_[:, 2])):
    fc, fpy = np.mean(dc[:, 2] == m), np.mean(dp_[:, 2] == m)
    print(f'      P(m = {int(m)}): C {fc:.3f}, Python {fpy:.3f}')

print('DLR sweep with shared random numbers')


def dlr_case(name, lik_type, llfn_py, fix11, z, extra):
    cg = CholGraph(adj)
    Phi0 = np.linalg.cholesky(Om).T.copy()
    if fix11:
        Phi0 = Phi0 / Phi0[0, 0]
    cg.complete(Phi0)
    log_sd = np.full(cg.n_free, math.log(0.3))
    st = Streams(5); st.to_c()
    ll0 = llfn_py(Phi0.T @ Phi0)[0]
    lsp = log_sd.copy()
    Phi_p, A_p, ll_p, _, nacc_p = dlr_sweep(Phi0.copy(), cg, llfn_py, 0.9, ll0, z, 3.0, np.eye(p), lsp, st,
                                            fix11=fix11, adapt=True, adapt_rate=0.2)
    aPhi, pPhi = D(Phi0.copy()); aA, pA = D(np.zeros((p, p))); aadj, padj = I(adj)
    ls, pls = D(log_sd.copy()); ll = ct.c_double(ll0)
    nacc_c = lib.t_dlr_sweep(p, pPhi, pA, padj, lik_type, *extra, ct.c_double(0.9), ct.byref(ll), ct.c_double(z),
                             ct.c_double(3.0), D(np.eye(p))[1], pls, int(fix11), 1, ct.c_double(0.2))
    check(f'{name}: Phi', aPhi, Phi_p, tol=1e-9)
    check(f'{name}: log-likelihood', ll.value, ll_p, tol=1e-9)
    check(f'{name}: adapted proposal scales', ls, lsp, tol=1e-12)
    print(f'      accepted {nacc_c} (C) and {nacc_p} (Python); random numbers used: C {c_used()}, '
          f'Python {[st.iu, st.iz, st.ie]}')
    if nacc_c != nacc_p or c_used() != [st.iu, st.iz, st.ie]:
        fails.append(name + ' counts')


nul = (0, I([0])[1], D([0.0])[1], I([0])[1], D([0.0])[1], ct.c_double(0), ct.c_double(0), D(np.zeros((p, p)))[1],
       D(np.eye(p))[1], ct.c_double(0))
dlr_case('prior only (fix11 = False)', 0, lambda O: (0.0, None), False, 1.0, nul)
dlr_case('prior only (fix11 = True)', 0, lambda O: (0.0, None), True, 2.3, nul)
# spectral likelihood (STRUCTURED-RO with a = 0.7, b = 1.3, m = 2, five matrices)
ro.Xs, ro.n = Xs, 5


def ll_ro(O):
    sp_ = ro._spec(O)
    return (-np.inf, None) if sp_ is None else (ro._ll(sp_[0], sp_[2], 0.7, 1.3, 2), None)


ext = (1, I([5])[1], D(Rall)[1], I([3])[1], D([0.7, 0.0, 1.3])[1], ct.c_double(0), ct.c_double(0),
       D(np.zeros((p, p)))[1], D(np.eye(p))[1], ct.c_double(0))
dlr_case('spectral likelihood (RO)', 1, ll_ro, True, 1.7, ext)
# SN-IND and MVGGM likelihoods for Omega given Upsilon
sn = SNInd(adj, adj, rng=np.random.default_rng(1))
sn.Ups = Ups
sn.Xs, sn.n = Xs, 5
LinvU, ldU = sn._fixed_factor(Ups)
from structured.components import _sym_quad   # noqa: E402
SU = _sym_quad(Xs, Ups)
const = -0.5 * 5 * sn.q * math.log(2 * math.pi)


def ll_sn(O):
    ld = sn._logdetQ(LinvU, ldU, O)
    return (-np.inf, None) if ld == -np.inf else (const + 0.5 * 5 * ld - 0.5 * float(np.sum(O * SU)), None)


aS, pS = D(SU); aL, pL = D(LinvU)
dlr_case('SN-IND likelihood', 2, ll_sn, True, 1.1,
         (0, I([0])[1], D([0.0])[1], I([0])[1], D([0.0])[1], ct.c_double(5), ct.c_double(const), pS, pL, ct.c_double(ldU)))
cst_mn = -0.5 * 5 * p * p * math.log(2 * math.pi) + 0.5 * 5 * p * np.linalg.slogdet(Ups)[1]


def ll_mn(O):
    return cst_mn + 0.5 * 5 * p * np.linalg.slogdet(O)[1] - 0.5 * float(np.sum(O * SU)), None


dlr_case('MVGGM likelihood', 3, ll_mn, True, 1.1,
         (0, I([0])[1], D([0.0])[1], I([0])[1], D([0.0])[1], ct.c_double(5), ct.c_double(cst_mn), pS, pL, ct.c_double(0)))

print('\nall checks passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
