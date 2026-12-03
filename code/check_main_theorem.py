#!/usr/bin/env python3
"""Numerical checks related to the main-theorem proof (see latex/main_bound_proof.tex).

Part 1: displayed bounds and intermediate arithmetic of the proof, with logs and exponentials evaluated by mpmath at 50 digits.
Part 2: the parameter relations over a grid of (n, T, rho) in the non-trivial regime.
Part 3: deterministic lemmas (survival sandwich, death counts, weighted deaths, variation, potential
        inequality, slow-branch regret bound) evaluated numerically on 12 concrete cost sequences with
        generic parameters, using a quadrature for the survival integrals.
These are arithmetic and numerical sanity checks, not proofs. A failed check raises AssertionError.
Run with plain `python3` (not `python3 -O`), so that assertions stay active.
"""
if not __debug__:
    raise SystemExit("assertions are disabled; run without -O")
from fractions import Fraction as _Fr
import mpmath as _mp
class F(_Fr):
    def _c(self,o): return _mp.mpf(self.numerator)/self.denominator
    def __lt__(s,o): return (s._c(o) < o) if isinstance(o,_mp.mpf) else _Fr.__lt__(s,o)
    def __gt__(s,o): return (s._c(o) > o) if isinstance(o,_mp.mpf) else _Fr.__gt__(s,o)
    def __le__(s,o): return (s._c(o) <= o) if isinstance(o,_mp.mpf) else _Fr.__le__(s,o)
    def __ge__(s,o): return (s._c(o) >= o) if isinstance(o,_mp.mpf) else _Fr.__ge__(s,o)
import math, random
import mpmath as mp
import numpy as np

mp.mp.dps = 50
ok = []
def check(name, cond):
    assert cond, name
    ok.append(name)

# ---------------- Part 1: displayed constants ----------------
log2, log4, e10 = mp.log(2), mp.log(4), mp.e ** 10
check("110(log4)^2 > 211", 110 * log4 ** 2 > 211)
f = lambda K: mp.e ** (K / 2) / K ** mp.mpf(1.5)
check("endpoint values of e^{K/2}/K^{3/2}", abs(f(log4) - mp.mpf("1.2255")) < 1e-3 and abs(f(20) - mp.mpf("246.263")) < 1e-2)
check("max on [log4,20] < 422", max(f(log4), f(20)) < 422 and all(f(log4 + (20 - log4) * j / 2000) < 422 for j in range(2001)))
check("log2 > 693/1000", log2 > F(693, 1000) and 2 * (F(1, 3) + F(1, 81) + F(1, 1215)) > F(693, 1000))
check("(447/100)^2 < 20", F(447, 100) ** 2 < 20)
check("20000 < e^10 < 22027", 20000 < e10 < 22027)
check("22027/(20*4.47) < 247", F(22027) / (20 * F(447, 100)) < 247)
check("1/(20e) < 1/50", 1 / (20 * mp.e) < F(1, 50))
check("5/1176 < 1/235", F(5, 1176) < F(1, 235))
check("eps/(1-eps) <= 1/234 at eps=5/1176 (the rho=1 case of eps/(1-eps) <= rho/234)", F(5, 1176) / (1 - F(5, 1176)) <= F(1, 234))
check("e^{-1/3} >= 58/81", mp.e ** (-mp.mpf(1) / 3) >= F(58, 81) and 1 - F(1, 3) + F(1, 18) - F(1, 162) == F(58, 81))
check("(234/235)(58/81) > 7/10", F(234, 235) * F(58, 81) > F(7, 10))
check("a/q constant 7210200", F(61, 5) * F(197, 600) * 180 * 10000 == 7210200)
check("50/441 and 6/5", F(176, 175) * F(441, 391) == F(11088, 9775) and F(11088, 9775) < F(6, 5) and mp.e ** (mp.mpf(50) / 441) <= F(441, 391))
check("bad proposal constant", F(21, 5) / F(7, 10) == 6 and 2 + 1 + F(6, 5) == F(21, 5))
check("failure sum", F(403, 600) + F(20, 61) == F(36583, 36600) and 1 - F(36583, 36600) - F(1, 4096) == F(4129, 18739200))
check("log A coefficient", F(2, 3) + F(1, 234) + F(1, 3000) == F(403, 600) - F(23, 58500))
check("8 log 2 > 16/3 > 3+1/117", 8 * log2 > F(16, 3) > 3 + F(1, 117))
check("249/49 >= 5", F(249, 49) >= 5)
terms = [F(61, 30) * F(9, 16) * F(5, 98), F(5, 4) * F(9, 16) * F(5, 98), F(15, 4) * F(50, 49) * F(3, 4),
         F(403, 4800) * F(9, 16) * F(5, 98), F(9, 16) * F(5, 98) / (8192 * 10000)]
check("five remainder terms", terms == [F(183, 3136), F(225, 6272), F(1125, 392), F(1209, 501760), F(9, 25690112000)])
check("remainder < 2967/1000", sum(terms[:4]) + F(1, 10 ** 9) < F(2967, 1000))
check("final constant", F(61, 10) * 18 == F(549, 5) and all(F(549, 5) - F(61, 2) * F(r, 100) + 3 * F(r, 100) ** 2 < 110 for r in range(1, 101)))

# ---------------- Part 2: parameter relations on a grid ----------------
def params(n, T, rho):
    b, L, K = mp.log(2 * n), mp.log(4 * n * T), mp.log(4 * T)
    Lam = K - mp.log(K / 20)
    q = 1 + 3 * mp.log(n) / rho
    E = mp.sqrt(T * L) * b ** 2 * Lam / rho ** 3
    return b, L, K, Lam, q, E
count = 0
for n in [2, 3, 10, 1000, 10 ** 6]:
    for rho in [mp.mpf(1), mp.mpf("0.5"), mp.mpf("0.06"), mp.mpf("0.001")]:
        for logT in range(20, 400, 7):
            T = mp.floor(mp.e ** logT)             # integer horizon
            b, L, K, Lam, q, E = params(n, T, rho)
            if 110 * E >= T:
                continue                       # trivial branch
            count += 1
            assert K > 20 and Lam > 20 and mp.mpf(49) / 50 * K <= Lam <= K
            theta, k, gam = rho / (3 * q), 3 * q * Lam / rho, mp.mpf(403) * rho / 600
            eps = K * q / (80 * (q + k))
            C = q + mp.log(n) - mp.log(1 - eps)
            J = (2 * k + 6 * q) * C + k + 1
            a = mp.mpf(61) / 10 * (1 - gam) * J * mp.sqrt(T * L) / rho
            H = (mp.log(2 * n * T) + 1) * mp.sqrt(T / L)
            assert q > 3 and q <= 3 * b / rho and k > 180 and mp.sqrt(T) > 10000
            assert abs(T * mp.e ** (-Lam) - K / 80) < 1e-30 * K
            assert eps <= 5 * rho / 1176 and -mp.log(1 - eps) <= rho / 234
            beta = (1 - eps) * mp.e ** (-q * theta)
            assert beta > mp.mpf(7) / 10 and q / a <= rho / 3000 and a > 1
            assert k / (k - 1) * T ** (1 / k) <= mp.mpf(6) / 5
            assert H <= mp.mpf(5) / 4 * mp.sqrt(T * L)
            assert 2 * C + 1 <= 2 * (3 + rho) * b / rho
            D = mp.e ** (q * theta) / (1 - eps)
            A = D * (1 + 1 / a) ** q * n ** (1 / (q - 1))
            assert mp.log(A) < gam and (1 - gam) * A <= 1
            RT = a * rho / 3 + (1 + (1 - gam) * q * K) * H + gam * mp.sqrt(T * L) / 8 + rho / 8192
            assert RT < 110 * E, (n, rho, logT, RT / E)
            assert (1 - gam) * 2 * J * mp.sqrt(T * L) / a <= mp.mpf(20) / 61 * rho * (1 + mp.mpf(10) ** -40)
            mcap = mp.ceil(mp.log(8192 * T ** 2 / rho, 2))
            assert T * mp.mpf("0.3") ** mcap <= rho / (8192 * T)
check("parameter relations on %d grid points" % count, count > 100)

# ---------------- Part 3: deterministic lemmas on concrete sequences ----------------
def run_case(n, T, seed, kind, q, theta, k, a):
    rng = np.random.default_rng(seed)
    if kind == "iid":
        c = rng.random((T, n)) * rng.random(n)
    elif kind == "switch":
        c = np.ones((T, n)); seg = T // 6
        for s in range(6):
            c[s * seg:(s + 1) * seg, s % n] = 0.0
    elif kind == "onegood":
        c = np.ones((T, n)); c[:, 0] = 0.0
    else:                                       # alternating
        c = np.zeros((T, n)); c[::2, 0] = 1.0; c[1::2, 1:] = 1.0
    L = math.log(4 * n * T); eta = math.sqrt(L / T); alpha = 1 / (2 * T)
    H = (math.log(2 * n * T) + 1) / eta
    v = np.full(n, 1.0 / n); m = np.zeros(T); fast = 0.0
    for t in range(T):
        w = v * np.exp(-eta * c[t]); s = w.sum()
        m[t] = -math.log(s) / eta; fast += float(v @ c[t])
        v = (1 - alpha) * w / s + alpha / n
    M = np.concatenate([[0.0], np.cumsum(m)]); Cc = np.vstack([np.zeros(n), np.cumsum(c, axis=0)])
    X = Cc - M[:, None]; U = np.maximum.accumulate(X, axis=0); Ex = U - X
    assert Ex.min() >= -1e-9 and Ex.max() <= H + 1e-9
    assert fast <= M[T] + eta * T / 8 + 1e-9
    dU = np.diff(U, axis=0); assert dU.min() >= -1e-12 and dU.max() <= 1 + 1e-12
    ell = np.log1p(U / a)                                   # (T+1, n)
    Lam = k * theta; eps = T * math.exp(-Lam) * q / (q + k); assert eps < 0.5
    # survival integrals s_i(t) on a z-grid (variable y = q z, Gauss-Laguerre-like trapezoid in y)
    y = np.linspace(0, 40, 4001); z = y / q; wz = np.exp(-y); dy = y[1] - y[0]
    trap = np.full_like(y, dy); trap[0] = trap[-1] = dy / 2
    trap /= np.sum(wz * trap)                               # normalize the quadrature weights to total mass 1
    logsurv = np.zeros((n, z.size)); s_it = np.ones((T + 1, n))
    for t in range(1, T + 1):
        h = np.minimum(1.0, np.exp(k * (ell[t][:, None] - z[None, :] - theta)))
        with np.errstate(divide="ignore"):
            logsurv += np.log1p(-h)
        s_it[t] = (np.exp(logsurv) * wz * trap).sum(axis=1)
    wgt = np.exp(-q * ell)
    tol = 2e-3                                              # quadrature error
    assert (s_it >= (1 - eps) * wgt * (1 - tol)).all() and (s_it <= math.exp(q * theta) * wgt * (1 + tol)).all(), "sandwich"
    S = s_it.mean(axis=1); d = 1 - S[1:T] / S[0:T - 1]      # d_t, t = 1..T-1
    assert (s_it > 0).all() and (s_it <= 1 + 1e-9).all() and (d >= -1e-9).all() and (d <= 1 + 1e-9).all(), "survival and death probabilities lie in [0,1]"
    EN = d.sum()
    assert EN <= q * math.log(1 + T / a) - math.log(1 - eps) + 1e-6, "death count"
    u = U.min(axis=1); f = a / (a + u)
    Cconst = q + math.log(n) - math.log(1 - eps)
    assert (f[1:T] * d).sum() <= Cconst + 1e-6, "weighted deaths"
    Q = s_it / s_it.sum(axis=1, keepdims=True)
    var = np.abs(np.diff(Q[:T], axis=0)).sum()
    assert var <= 2 * EN + 1e-6, "variation"
    Dc = math.exp(q * theta) / (1 - eps)
    p = wgt / wgt.sum(axis=1, keepdims=True)
    assert (Q <= Dc * p * (1 + tol)).all(), "Q <= D p"
    A = Dc * (1 + 1 / a) ** q * n ** (1 / (q - 1))
    Phi = lambda Uv: ((a + Uv) ** (1 - q)).sum() ** (-1 / (q - 1))
    lhs = (Q[:T] * dU).sum()
    assert lhs <= A * (Phi(U[T]) - Phi(U[0])) * (1 + tol) + 1e-9, "potential"
    G = Cc[T].min() - M[T]
    slow = (Q[:T] * c).sum() - Cc[T].min()
    bound = (A - 1) * G + a * A * (1 - n ** (-1 / (q - 1))) + (A + EN) * H
    assert slow <= bound + 1e-6 + tol * abs(bound), "slow-branch regret"
    return dict(kind=kind, EN=round(float(EN), 2), slow=round(float(slow), 1), bound=round(float(bound), 1), G=round(float(G), 1))

res = []
for kind in ["iid", "switch", "onegood", "alt"]:
    for (n, T, q, theta, k, a) in [(2, 3000, 3.0, 0.2, 60.0, 20.0), (4, 2000, 4.0, 0.1, 150.0, 8.0), (3, 4000, 2.5, 0.25, 50.0, 60.0)]:
        res.append(run_case(n, T, 1, kind, q, theta, k, a))
check("deterministic lemmas on %d sequences" % len(res), len(res) == 12)
for r in res:
    print(r)
print("PASSED %d checks:" % len(ok))
for name in ok:
    print("  -", name)
