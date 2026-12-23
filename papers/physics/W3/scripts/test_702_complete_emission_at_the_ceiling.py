#!/usr/bin/env python3
"""
test_702 -- COMPLETE EMISSION AT THE CEILING: WHY EVAPORATION ENDS IN A FINAL BURST, WITH NO REMNANT

For W3 (Section 2, Proposition 2.3) and derivation Proposition 41.5. Written for Hexagon's moderation of
14 December 2026, which asked for an argument for complete emission at the endpoint: M = T alone does not
make the last quantum carry everything, since the temperature sets the typical energy of a quantum, not its size.

The argument. The leaf carries a throat of mass M only for M >= M_end = 1/(4 G Lambda) (Proposition 2.1: the
vertex curvature 1/4GM is at most the ceiling Lambda). Energy is conserved in each emission. So an emission of
energy w from a hole of mass M leaves a throat of mass M - w if M - w >= M_end, and otherwise no throat at all:
what is left cannot be a throat, so the whole mass M goes out as quanta. The ending channel is the band
(M - M_end, M] of the spectrum, never empty, and at M = M_end it is the whole spectrum. Its rate is positive and
continuous on [M_end, M_0], so it has a positive minimum c, and the chance that a hole is still there after a
time t is at most exp(-c t). With probability one evaporation ends in a burst carrying everything left.

Model of the spectrum (only its positivity matters for the conclusion). Parikh and Wilczek's energy-conserving
emission: the Boltzmann factor exp(-w/T) becomes exp(Delta S), Delta S = S(M - w) - S(M) = -8 pi G w (M - w/2),
with S = 4 pi G M^2. Rate density dGamma/dw = (27 G^2 M^2 / pi) w^2 exp(Delta S) (one massless boson, the
geometric-optics cross-section 27 pi G^2 M^2). Planck units G = 1, Lambda = sqrt(6 pi) (G Lambda^2 = 6 pi).

PRE-REGISTERED:
  P1 [exact] Delta S(w) = S(M - w) - S(M) = -8 pi G w (M - w/2); at w = M it is -S(M); S(M_end) = 1/24 and
     S(2 sqrt3 M_end) = 1/2 (with G Lambda^2 = 6 pi).
  P2 [exact] The ceiling's channel map: for M >= M_end the emissions that leave no throat are exactly
     w in (M - M_end, M], an interval of length min(M, M_end) > 0; at M = M_end it is all of (0, M].
  P3 [numeric] The ending fraction of the spectrum, f(M) = int_{M-M_end}^M / int_0^M: f(M_end) = 1,
     f(2 sqrt3 M_end) = 0.6145, f(2 sqrt6 M_end) = 0.4497 (to 1e-3), decreasing on [M_end, 8 M_end].
  P4 [numeric] The ending rate Gamma_end(M) is positive on [M_end, 2 sqrt6 M_end], with minimum at M_end,
     c = 1.75e-6 (Planck units, to 2%): survival to time t is at most exp(-c t).
  P5 [Monte Carlo] 100000 chains from M_0 = 2 sqrt6 M_end and 100000 from 8 M_end, sampling w from the spectrum:
     every chain ends in a burst within 60 emissions; every burst carries a mass in [M_end, M_0]; no chain
     leaves a throat below M_end.
  C1 [control, must fail] Refuse the ending band (resample w <= M - M_end): after 60 emissions no chain has
     ended and every hole sits within 1e-3 M_end of M_end, a remnant at the ceiling. So the ending channel is
     what removes the remnant.
  C2 [control, must fail] M = T alone does not end the hole: from M = 2 sqrt3 M_end the chance of a partial
     emission, which leaves a throat, is 0.3855 > 0 (the moderator's point, which the argument answers).
  C3 [control, must fail] Without the ceiling (M_end -> eps), the mean number of emissions before the hole
     falls below eps grows with log(1/eps) and has no bound: the end in finitely many steps is the ceiling's.

Re-posed checks: C1. Its first run hung before any result: the chains reached the ceiling to machine precision,
so the band left to sample was empty. A hole at the ceiling now stays put (it has no partial emission left), and the
step count is 60 instead of 200. P1-P5, C2 and C3 are unchanged.
"""
import functools
import sys
import time
import numpy as np
import sympy as sp
from scipy.integrate import quad

print = functools.partial(print, flush=True)
T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] Parikh-Wilczek exponent and the endpoint entropies")
G, Lam, M, w = sp.symbols("G Lambda M w", positive=True)
S = lambda m: 4 * sp.pi * G * m ** 2
dS = sp.expand(S(M - w) - S(M))
Mend = 1 / (4 * G * Lam)
GL = {G: 6 * sp.pi / Lam ** 2}
ok = sp.simplify(dS - (-8 * sp.pi * G * w * (M - w / 2))) == 0 and sp.simplify(dS.subs(w, M) + S(M)) == 0 \
    and sp.simplify(S(Mend).subs(GL)) == sp.Rational(1, 24) \
    and sp.simplify(S(2 * sp.sqrt(3) * Mend).subs(GL)) == sp.Rational(1, 2)
check("Delta S = -8 pi G w (M - w/2); -S(M) at w = M; S(M_end) = 1/24; S(2 sqrt3 M_end) = 1/2", ok)

# numerics in Planck units
L = np.sqrt(6 * np.pi)
ME = 1 / (4 * L)
Sn = lambda m: 4 * np.pi * m * m


def dens(x, m):
    return (27 * m * m / np.pi) * x * x * np.exp(Sn(m - x) - Sn(m))


def envelope(m, wmax):
    # exact bound on (0, wmax], wmax <= m: x^2 <= wmax^2 and exp(Delta S) <= 1 there (Delta S <= 0)
    return (27 * m * m / np.pi) * wmax * wmax


# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] the ceiling's channel map")
Mv = sp.symbols("M_v", positive=True)
# remainder M - w is a throat iff M - w >= M_end; so the ending band is w > M - M_end, w <= M
band_lo = sp.Max(0, Mv - Mend)
length = sp.simplify(Mv - band_lo)
ok_len = all(abs(float(length.subs({Mv: k * Mend}).subs({G: 1, Lam: L})) - min(k, 1) * ME) < 1e-15
             for k in (1, 1.3, 2, 3.4641, 10))
ok_end = float((Mend - sp.Max(0, Mend - Mend)).subs({G: 1, Lam: L})) == float(Mend.subs({G: 1, Lam: L}))
check("ending band (M - M_end, M] has length min(M, M_end) > 0; at M = M_end it is all of (0, M]", ok_len and ok_end)


# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] the ending fraction of the spectrum")
def frac(m, me=ME):
    tot = quad(dens, 0, m, args=(m,), epsabs=0, epsrel=1e-12)[0]
    end = quad(dens, max(0.0, m - me), m, args=(m,), epsabs=0, epsrel=1e-12)[0]
    return end / tot


f1, fT, f1nat = frac(ME), frac(2 * np.sqrt(3) * ME), frac(2 * np.sqrt(6) * ME)
grid = np.linspace(1, 8, 141)
fg = [frac(k * ME) for k in grid]
mono = all(fg[i + 1] < fg[i] + 1e-12 for i in range(len(fg) - 1))
check("f(M_end) = 1, f(2 sqrt3 M_end) = 0.6145, f(2 sqrt6 M_end) = 0.4497; decreasing on [M_end, 8 M_end]",
      abs(f1 - 1) < 1e-12 and abs(fT - 0.6145) < 1e-3 and abs(f1nat - 0.4497) < 1e-3 and mono,
      f"f = {f1:.4f}, {fT:.4f}, {f1nat:.4f}")


# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] the ending rate's positive minimum")
def gend(m):
    return quad(dens, max(0.0, m - ME), m, args=(m,), epsabs=0, epsrel=1e-12)[0]


gm = np.array([gend(k * ME) for k in np.linspace(1, 2 * np.sqrt(6), 200)])
c = gm.min()
check("Gamma_end > 0 on [M_end, 2 sqrt6 M_end], minimum at M_end, c = 1.75e-6", (gm > 0).all()
      and int(gm.argmin()) == 0 and abs(c / 1.75e-6 - 1) < 0.02, f"c = {c:.4e}, survival <= exp(-c t)")


# ------------------------------------------------------------------------------------------------- P5
print("P5  [Monte Carlo] chains from 2 sqrt6 M_end and from 8 M_end")
rng = np.random.default_rng(702)
okP5 = True
for k in (2 * np.sqrt(6), 8.0):
    M0 = k * ME
    n = 100000
    m = np.full(n, M0)
    alive = np.ones(n, bool)
    burst = np.full(n, np.nan)
    steps = np.zeros(n, int)
    below = 0
    for s in range(60):
        idx = np.where(alive)[0]
        if idx.size == 0:
            break
        # exact rejection sampling from each chain's own spectrum
        mm = m[idx]
        env = envelope(mm, mm)
        ws = np.full(idx.size, np.nan)
        todo = np.arange(idx.size)
        while todo.size:
            x = rng.uniform(0, 1, todo.size) * mm[todo]
            u = rng.uniform(0, 1, todo.size) * env[todo]
            acc = u < dens(x, mm[todo])
            ws[todo[acc]] = x[acc]
            todo = todo[~acc]
        rem = mm - ws
        steps[idx] += 1
        ends = rem < ME
        burst[idx[ends]] = mm[ends]
        alive[idx[ends]] = False
        keep = idx[~ends]
        m[keep] = rem[~ends]
        below += int((m[keep] < ME).sum())
    ok_k = (not alive.any()) and below == 0 and np.nanmin(burst) >= ME * (1 - 1e-12) \
        and np.nanmax(burst) <= M0 * (1 + 1e-12)
    okP5 = okP5 and ok_k
    q = np.quantile(burst / ME, [0.1, 0.5, 0.9])
    print(f"      M0 = {k:.3f} M_end: ended {int((~alive).sum())}/{n}, max emissions {steps.max()}, "
          f"mean {steps.mean():.2f}; burst mass / M_end 10/50/90% = {q[0]:.2f}/{q[1]:.2f}/{q[2]:.2f}")
check("every chain ends in a burst within 60 emissions; burst in [M_end, M_0]; no throat below M_end", okP5)

# ------------------------------------------------------------------------------------------------- C1
print("C1  [control] refuse the ending band: the hole stalls at the ceiling")
rng = np.random.default_rng(7021)
n = 2000
m = np.full(n, 2 * np.sqrt(6) * ME)
for s in range(60):
    mm = m.copy()
    wmax = mm - ME
    env = envelope(mm, wmax) + 1e-300
    ws = np.zeros(n)
    todo = np.where(wmax > 1e-12 * ME)[0]  # a hole at the ceiling has no partial emission left; it stays
    while todo.size:
        x = rng.uniform(0, 1, todo.size) * wmax[todo]
        u = rng.uniform(0, 1, todo.size) * env[todo]
        acc = u < dens(x, mm[todo])
        ws[todo[acc]] = x[acc]
        todo = todo[~acc]
    m = mm - ws
stall = (m >= ME).all() and (m - ME < 1e-3 * ME).all()
check("control: with the ending band refused, no chain ends and all sit within 1e-3 M_end of M_end", stall,
      f"max (M - M_end)/M_end = {((m - ME) / ME).max():.2e}")

# ------------------------------------------------------------------------------------------------- C2
print("C2  [control] M = T alone does not end the hole")
pT = 1 - frac(2 * np.sqrt(3) * ME)
check("control: from M = T the partial-emission chance is 0.3855 > 0", abs(pT - 0.3855) < 1e-3 and pT > 0,
      f"{pT:.4f}")

# ------------------------------------------------------------------------------------------------- C3
print("C3  [control] without the ceiling the number of emissions is unbounded")
rng = np.random.default_rng(7022)
means = []
for eps in (1e-1, 1e-2, 1e-3):
    me = eps * ME
    n = 4000
    m = np.full(n, 2 * np.sqrt(6) * ME)
    alive = np.ones(n, bool)
    steps = np.zeros(n, int)
    for s in range(400):
        idx = np.where(alive)[0]
        if idx.size == 0:
            break
        mm = m[idx]
        env = envelope(mm, mm)
        ws = np.full(idx.size, np.nan)
        todo = np.arange(idx.size)
        while todo.size:
            x = rng.uniform(0, 1, todo.size) * mm[todo]
            u = rng.uniform(0, 1, todo.size) * env[todo]
            acc = u < dens(x, mm[todo])
            ws[todo[acc]] = x[acc]
            todo = todo[~acc]
        rem = mm - ws
        steps[idx] += 1
        ends = rem < me
        alive[idx[ends]] = False
        m[idx[~ends]] = rem[~ends]
    means.append(steps.mean())
grows = means[0] < means[1] < means[2] and (means[2] - means[1]) > 0.5 * (means[1] - means[0]) > 0
check("control: mean emissions grow with log(1/eps) as the ceiling is removed", grows,
      "means = " + ", ".join(f"{v:.2f}" for v in means))

print()
print(f"{len(FAILURES)} failure(s); {time.time() - T0:.1f} s")
sys.exit(1 if FAILURES else 0)
