"""Exhaustive RRAP solver. Volume, cost and weight depend only on (n_i, r_i), and system unreliability is increasing in every
subsystem unreliability, so for given (n_i, r_i) the best (nA, nS, K) is the pointwise minimum (envelope) of the subsystem
unreliability. For every feasible n the active cost constraint is written as cost shares; all shares on a grid are evaluated
with tables, and the best candidates are polished with exact evaluations."""
import numpy as np, itertools
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
from model import *
GU = np.linspace(np.log(1e-3), np.log(1.2), 260)
def options(n, pol):
    for nA in range(n, 0, -1):
        nS = n - nA
        for K in (range(1, nA + 1) if (pol == "free" and nS) else (1,)): yield nA, nS, K
def ev(o, u, c): return expected_F(*o, u, c["rho"], c.get("p", 0), c.get("w", 0), c.get("sigma", 0), c.get("delta", 0), c=c.get("c", 1.0))
def envelope(c, pol, nmax=6):
    T = {}
    for n in range(1, nmax + 1):
        ops = list(options(n, pol)); L = np.log(np.array([ev(o, np.exp(GU), c) for o in ops])); T[n] = (ops, L.min(0), L, [CubicSpline(GU, l) for l in L])
    return T
def feasible_n(prob, nmax=6):
    P = PROB[prob]; N = np.array(list(itertools.product(range(1, nmax + 1), repeat=5)))
    return N[((N**2 @ P["v"]) <= P["V"]) & (((N * np.exp(N / 4)) @ P["wt"]) <= P["W"])]
_sh = {}
def shares(m=36):
    if m not in _sh:
        c = np.array(list(itertools.combinations(range(1, m), 4))); c = np.hstack([np.zeros((len(c), 1), int), c, np.full((len(c), 1), m)]); _sh[m] = np.diff(c, axis=1)
    return _sh[m]
def u_of(prob, i, n, s): return 1000 * (np.array(PROB[prob]["al"])[i] * 1e-5 * (n + np.exp(n / 4)) / (s * PROB[prob]["C"]))**(2 / 3)
def solve(prob, c, pol, m=36, keep=12, T=None):
    T = T or envelope(c, pol); S = shares(m); st = PROB[prob]["st"]; cand = []
    tab = {(i, n): np.exp(np.interp(np.log(u_of(prob, i, n, np.arange(1, m) / m)), GU, T[n][1], right=0.0)) for i in range(5) for n in T}
    for n in feasible_n(prob):
        q = np.stack([tab[i, n[i]][S[:, i] - 1] for i in range(5)], -1); f = system(q, st); j = np.argpartition(f, 2)[:2]
        cand += [(f[k], tuple(int(x) for x in n), S[k] / m) for k in j]
    cand.sort(key=lambda z: z[0]); best = None
    for _, n, s in cand[:keep]:
        for _ in range(4):                                  # alternate strategy choice and exact polish
            u = np.array([u_of(prob, i, n[i], s[i]) for i in range(5)])
            k = [int(np.argmin([sp(np.log(u[i])) for sp in T[n[i]][3]])) for i in range(5)]; o = [T[n[i]][0][k[i]] for i in range(5)]; sp = [T[n[i]][3][k[i]] for i in range(5)]
            def fun(z):
                e = np.exp(np.append(z, 0) - max(z.max(), 0)); e /= e.sum()
                return np.log(system(np.exp(np.array([float(sp[i](np.log(u_of(prob, i, n[i], e[i])))) for i in range(5)])), st))
            r = minimize(fun, np.log(s[:4] / s[4]), method="BFGS", options=dict(gtol=1e-7)); e = np.exp(np.append(r.x, 0)); s2 = e / e.sum()
            done = np.abs(s2 - s).max() < 1e-4; s = s2
            if best is None or r.fun < best["lnF"] - 1e-12:
                uu = [float(u_of(prob, i, n[i], s[i])) for i in range(5)]
                best = dict(lnF=float(r.fun), F=float(np.exp(r.fun)), n=n, design=[tuple(map(int, x)) for x in o], r=[float(np.exp(-x)) for x in uu])
            if done: break
    best['F_spline'] = best['F']; best['F'] = evaluate(prob, best, c); best['lnF'] = float(np.log(best['F']))
    return best
def evaluate(prob, d, c): return float(system(np.array([ev(o, -np.log(r), c)[0] for o, r in zip(d["design"], d["r"])]), PROB[prob]["st"]))
