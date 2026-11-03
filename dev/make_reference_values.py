#!/usr/bin/env python3
"""Reference values for the tests of the R package (structured/tests/test_reference.R), computed with the Python
implementation (SimulationStudy-version1). Writes structured/inst/testdata/reference_values.R.

Usage (from the folder STRUCTURED-R-code):  python3 dev/make_reference_values.py
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'SimulationStudy-version1'))
from structured import graphs as G                                         # noqa: E402
from structured import collapsed as C                                      # noqa: E402
from structured.linalg import q_matrix, logdetQ_spectral, mat_power        # noqa: E402
from structured.gwishart import CholGraph                                  # noqa: E402
from structured.components import _rotated_sq, StructuredRO, SNInd, _alpha_from_theta, StructuredFP  # noqa: E402
from structured.mixture import poff_from_q, _Idx                           # noqa: E402

OUT = os.path.join(HERE, '..', 'structured', 'inst', 'testdata', 'reference_values.R')
os.makedirs(os.path.dirname(OUT), exist_ok=True)
L = ['# Reference values computed with the Python implementation (dev/make_reference_values.py).', 'ref <- list()']


def num(x):
    x = float(x)
    return repr(x) if np.isfinite(x) else ('Inf' if x > 0 else ('-Inf' if x < 0 else 'NaN'))


def mat(A):
    A = np.asarray(A, float)
    return f'matrix(c({", ".join(num(v) for v in A.ravel())}), {A.shape[0]}, {A.shape[1]}, byrow = TRUE)'


def vec(v):
    return 'c(' + ', '.join(num(x) for x in np.ravel(v)) + ')'


def arr(Xs):           # (n, p, p) -> p x p x n array
    Xs = np.asarray(Xs, float)
    n, p, _ = Xs.shape
    vals = ', '.join(num(v) for w in range(n) for v in Xs[w].ravel(order='F'))
    return f'array(c({vals}), c({p}, {p}, {n}))'


def put(name, expr):
    L.append(f'ref${name} <- {expr}')


rng = np.random.default_rng(2026)
p = 6
adj = G.erdos_renyi(p, 8, rng)
Om = G.pd_precision(adj, rng, scale=0.3, min_eig=0.3, random_weights=True)
Ups = 0.7 * np.eye(p) + 1.3 * mat_power(Om, 2)
put('adj', mat(adj))
put('Omega', mat(Om))
put('Ups', mat(Ups))
put('Q', mat(q_matrix(Om, Ups)))
I, J = np.triu_indices(p)
put('Poff', mat(poff_from_q(q_matrix(Om, Ups), np.flatnonzero(I != J), np.flatnonzero(I == J))))
lam, U = np.linalg.eigh(Om)
eta = 0.7 + 1.3 * lam ** 2
put('lam', vec(lam))
put('eta', vec(eta))
put('logdetQ', num(logdetQ_spectral(lam, eta)))
Xs = np.array([G.pd_precision(adj, rng, scale=0.4, random_weights=True) * rng.uniform(0.5, 2) for _ in range(5)])
put('Xs', arr(Xs))
ro = StructuredRO(adj, rng=np.random.default_rng(0))
ro.Xs, ro.n = Xs, 5
W = _rotated_sq(Xs, U)
put('ro_ll', num(ro._ll(lam, W, 0.7, 1.3, 2)))
# Laplace approximation of the (m, b) move
ro.lam, ro.U, ro.W, ro.a, ro.b, ro.m = lam, U, W, 0.7, 1.3, 2
for m in (1, 3):
    mu, s = ro._laplace(m, 0.8)
    put(f'laplace_m{m}', vec([mu, s]))
# Cholesky completion
cg = CholGraph(adj)
Phi = np.triu(rng.uniform(0.2, 1.0, (p, p))) + np.eye(p)
put('Phi_in', mat(Phi))
put('Phi_completed', mat(cg.complete(Phi.copy())))
# SN-IND log det Q(A, B)
sn = SNInd(adj, adj, rng=np.random.default_rng(1))
Linv, ld = sn._fixed_factor(Ups)
put('logdetQ_pair', num(sn._logdetQ(Linv, ld, Om)))
# spherical coordinates
theta = np.array([0.4, 1.2, 2.0, 0.7, 3.5])
put('theta', vec(theta))
put('alpha', vec(_alpha_from_theta(theta)))
put('fp_log_jac', num(StructuredFP._log_jac(type('o', (), {'p': p})(), theta)))
# Gauss-Hermite rule
gx, gw = np.polynomial.hermite_e.hermegauss(13)
put('gh_x', vec(gx))
put('gh_w', vec(gw / math.sqrt(2 * math.pi)))
# cluster marginal likelihoods m(S)
cases = []
for n_obs, beta in ((1, 1.0), (4, 1.0), (4, 0.6), (12, 0.83)):
    cfg = C.Config(p)
    sp = C.Spec(Om, cfg, beta)
    Xb = np.array([G.pd_precision(adj, rng, scale=0.4, random_weights=True) * rng.uniform(0.5, 2) for _ in range(n_obs)])
    Mm = np.triu(rng.normal(0, 0.1, (p, p)))
    Mm = Mm + np.triu(Mm, 1).T
    cases.append(f'list(X = {arr(Xb)}, M = {mat(Mm)}, beta = {beta}, logm = {num(sp.marginal(sp.W(Xb, Mm)))})')
put('marginal_cases', 'list(' + ', '.join(cases) + ')')
# partition priors
parts = [[0, 0, 0, 0, 0], [0, 1, 2, 3, 4], [0, 0, 1, 1, 0, 2], [0, 1, 0, 1, 2, 2, 3, 0, 0, 1, 4]]
put('partitions', 'list(' + ', '.join(vec(np.array(c) + 1) for c in parts) + ')')
put('log_prior_mixture', vec([C.log_prior_mixture(np.array(c)) for c in parts]))
put('log_prior_hmm_k0', vec([C.log_prior_hmm(np.array(c), 0.0) for c in parts]))
put('log_prior_hmm_k5', vec([C.log_prior_hmm(np.array(c), 5.0) for c in parts]))
# complete-data and observed-data log-likelihoods of a collapsed state
N = 7
Xo = np.array([G.pd_precision(adj, rng, scale=0.4, random_weights=True) for _ in range(N)])
Xo[:, np.arange(p), np.arange(p)] = 0.0
Xc = Xo.copy()
Xc[:, np.arange(p), np.arange(p)] = rng.normal(1.0, 0.2, (N, p))
c = np.array([0, 0, 1, 1, 1, 2, 0])
theta = {0: (0.5, 1.2, 1), 1: (2.0, 0.3, 3), 2: (0.1, 4.0, 2)}
Mm = np.triu(rng.normal(0, 0.1, (p, p)))
Mm = Mm + np.triu(Mm, 1).T
st = C.State()
st.cfg, st.ix, st.Om, st.M, st.theta, st.c, st.X = C.Config(p), _Idx(p), Om, Mm, theta, c, Xc
put('state', f'list(Xobs = {arr(Xo)}, X = {arr(Xc)}, c = {vec(c + 1)}, M = {mat(Mm)}, '
             f'theta = list({", ".join(f"list(a = {a}, b = {b}, m = {m}L)" for a, b, m in theta.values())}))')
put('complete_loglik', num(C.complete_loglik(st)))
put('observed_loglik', num(C.observed_loglik(st, Xo)))
# adjusted Rand index
a_ = np.array([0, 0, 1, 1, 2, 2, 2, 3]); b_ = np.array([1, 1, 1, 0, 0, 2, 2, 2])
put('ari', num(C.adjusted_rand(a_, b_)))
put('ari_a', vec(a_ + 1)); put('ari_b', vec(b_ + 1))
open(OUT, 'w').write('\n'.join(L) + '\n')
print('written', os.path.abspath(OUT))
