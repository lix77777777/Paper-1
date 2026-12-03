"""Numerical checks of explicit constants stated in the paper's proofs.

Each check names the LaTeX file where the constant appears. Checks use mpmath at 50 digits.
These are arithmetic sanity checks, not proofs. Run with plain `python3` (not `python3 -O`), so that assertions stay active.
The constants of the main-theorem proof are checked in more detail by check_main_theorem.py.
"""
if not __debug__:
    raise SystemExit("assertions are disabled; run without -O")
import mpmath as mp

mp.mp.dps = 50
ok = []


def check(name, cond):
    if not cond:
        raise AssertionError(name)
    ok.append(name)


# main_bound_proof.tex: failure budget of the main theorem
check("403/600 + 20/61 + 1/4096 < 1", mp.mpf(403) / 600 + mp.mpf(20) / 61 + mp.mpf(1) / 4096 < 1)

# limitation_proofs.tex: y e^{-y} <= int_y^{2y} e^{-x/2} dx = 2(e^{-y/2} - e^{-y}), on a grid of y in (0, 50)
check("y e^{-y} <= 2(e^{-y/2} - e^{-y}) on the grid y = k/100, k = 1..4999",
      all(y * mp.e ** (-y) <= 2 * (mp.e ** (-y / 2) - mp.e ** (-y)) for y in [mp.mpf(k) / 100 for k in range(1, 5000)]))

# main.tex: the interval T^{-1/2} <= min{T^{-1/6}, 0.06} is nonempty exactly for integer T >= 278
nonempty = lambda T: mp.mpf(T) ** (-mp.mpf(1) / 2) <= min(mp.mpf(T) ** (-mp.mpf(1) / 6), mp.mpf("0.06"))
check("interval nonempty at T = 278 and empty at T = 277; monotone on 278..10^5 sample",
      nonempty(278) and not nonempty(277) and all(nonempty(T) for T in range(278, 100000, 997)))

# mixture_proofs.tex (Theorem on two-expert MIX): A <= exp((1 + log 2) rho/16) gives A - 1 <= rho/4 on (0, 1]; sqrt(log 2)/2 < 0.42
check("exp((1 + log 2) rho / 16) - 1 <= rho / 4 for rho in (0, 1] (convex in rho; checked at rho = 1 and on a grid)",
      all(mp.e ** ((1 + mp.log(2)) * r / 16) - 1 <= r / 4 for r in [mp.mpf(k) / 1000 for k in range(1, 1001)]))
check("sqrt(log 2) / 2 < 0.42", mp.sqrt(mp.log(2)) / 2 < mp.mpf("0.42"))

# dartboard_lemmas.tex: failure bound (1/(2 sqrt 2) + 1/4) rho ~ 0.604 rho < rho
v = 1 / (2 * mp.sqrt(2)) + mp.mpf(1) / 4
check("1/(2 sqrt 2) + 1/4 = %.4f < 0.604 < 1" % float(v), v < mp.mpf("0.604") < 1)

print("PASSED", len(ok), "checks")
for x in ok:
    print("  -", x)
