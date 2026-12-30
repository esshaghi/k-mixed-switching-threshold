"""K-mixed subsystem with imperfect, possibly repaired switch.
State (a, s): a working active units, s usable spares (s = 0 also when the switch is out for good).
A unit failure that leaves fewer than K working units triggers a switch demand if s > 0:
  success (rho): (a, s-1);  failure: (a-1, s) with prob. p (switch repaired before next demand), else (a-1, 0).
A successful demand made when no other unit is running interrupts service; the subsystem survives it with probability c.
Idle switch failure at rate w: (a, s) -> (a, 0).  p = 0: permanent failure; p = 1: retry at the next failure.
1-out-of-n subsystem, exponential units with rate lam, cold spares.  Uniformisation: all terms non-negative."""
import numpy as np
from functools import lru_cache
from scipy.special import gammaln

@lru_cache(None)
def states(nA, nS):
    S = [(a, s) for a in range(1, nA + 1) for s in range(nS + 1)]
    return S, {x: i for i, x in enumerate(S)}

def F(nA, nS, K, lam, rho=1.0, p=0.0, w=0.0, t=1.0, c=1.0):
    """Unreliability at t for a batch of lam (rho, p, w broadcast). Shape of lam."""
    lam = np.atleast_1d(np.asarray(lam, float)); B = lam.size
    rho, p, w = (np.broadcast_to(np.asarray(x, float), (B,)) for x in (rho, p, w))
    S, ix = states(nA, nS); n = len(S); q = nA * lam + (w if nS else 0 * w)
    P = np.zeros((B, n + 1, n + 1)); P[:, n, n] = 1
    g = lambda a, s: ix[(a, s)] if a > 0 else n
    for (a, s), i in ix.items():
        f = a * lam / q; out = f.copy()
        if s > 0:
            P[:, i, g(a, 0)] += w / q; out = out + w / q
        if s > 0 and a - 1 < K:
            b = c if a == 1 else 1.0                        # other units bridge the switchover if a - 1 > 0
            P[:, i, g(a, s - 1)] += f * rho * b
            P[:, i, n] += f * rho * (1 - b)
            P[:, i, g(a - 1, s)] += f * (1 - rho) * p
            P[:, i, g(a - 1, 0)] += f * (1 - rho) * (1 - p)
        else:
            P[:, i, g(a - 1, s)] += f
        P[:, i, i] += 1 - out
    m = q * t; kmax = int(m.max() + 12 * np.sqrt(m.max()) + 40)
    v = np.zeros((B, 1, n + 1)); v[:, 0, ix[(nA, nS)]] = 1; tot = np.zeros(B)
    for k in range(kmax):
        tot += np.exp(k * np.log(m) - m - gammaln(k + 1)) * v[:, 0, n]
        v = v @ P
    return tot

def expected_F(nA, nS, K, u, rho0, p=0.0, w=0.0, sigma=0.0, delta=0.0, nh=12, nl=6, c=1.0):
    """E[F] with ln(lam/u) ~ N(-sigma^2/2, sigma^2) and rho ~ U[rho0-delta, min(1, rho0+delta)]."""
    from numpy.polynomial.hermite_e import hermegauss
    from numpy.polynomial.legendre import leggauss
    x, a = hermegauss(nh); a = a / a.sum(); y, b = leggauss(nl); b = b / 2
    lo, hi = rho0 - delta, min(1.0, rho0 + delta)
    if sigma == 0: x, a = np.zeros(1), np.ones(1)
    if hi - lo < 1e-12: y, b = np.zeros(1), np.ones(1)
    u = np.atleast_1d(np.asarray(u, float)); e = np.exp(sigma * x - sigma**2 / 2); r = (hi - lo) / 2 * y + (hi + lo) / 2
    L = (u[:, None, None] * e[None, :, None] * np.ones(len(r))).ravel(); R = np.broadcast_to(r, (len(u), len(e), len(r))).ravel()
    return np.einsum("ijk,j,k->i", F(nA, nS, K, L, R, p, w, c=c).reshape(len(u), len(e), len(r)), a, b)

PROB = {"P1": dict(st="sp", v=[2, 4, 5, 8, 4], V=180., al=[2.5, 1.45, .541, .541, 2.1], C=175., wt=[3.5, 4, 4, 3.5, 4.5], W=100.),
        "P2": dict(st="bridge", v=[1, 2, 3, 4, 2], V=110., al=[2.33, 1.45, .541, 8.05, 1.95], C=175., wt=[7, 8, 8, 6, 9.], W=200.)}

def system(q, st):
    q1, q2, q3, q4, q5 = (q[..., i] for i in range(5))
    if st == "sp": return (q1 + q2 - q1 * q2) * (q3 * q4 + q5 - q3 * q4 * q5)
    return (1 - q5) * (q1 * q3 + q2 * q4 - q1 * q3 * q2 * q4) + q5 * (q1 + q2 - q1 * q2) * (q3 + q4 - q3 * q4)

def lhs(prob, n, r):
    P = PROB[prob]; n = np.asarray(n, float); u = -np.log(np.asarray(r, float))
    return (np.dot(P["v"], n**2), np.dot(np.array(P["al"]) * 1e-5 * (1000 / u)**1.5, n + np.exp(n / 4)), np.dot(P["wt"], n * np.exp(n / 4)))
