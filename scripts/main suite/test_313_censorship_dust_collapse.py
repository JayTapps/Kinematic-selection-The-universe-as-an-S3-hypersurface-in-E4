#!/usr/bin/env python3
"""
test_313 -- COSMIC CENSORSHIP IN KS: THE CAP, CEILING-FLAMM, AND THE NAKED-SINGULARITY DUST COLLAPSE

Write-up: KS_extensions_writeup_oct26.md, L29 (derivation §76). Canon used: Proposition 40.3 and B5
(the kernel caps every energy density, rho < sigma), Remark 34j.10 (Ceiling-Flamm), Theorem 34j.3
(sigma = 9/4, Lambda^2 = 6 pi at G = 1). Planck units, G = c = hbar = 1.

PRE-REGISTERED:
  P1 [OS] Ceiling-Flamm in mean-density form. A spherical region of areal radius R whose mean density
          is rho_bar has 2M/R = (8 pi/3) rho_bar R^2; at rho_bar = sigma this is exactly (Lambda R)^2. So a
          region at the ceiling is inside its own horizon once R >= 1/Lambda, and in general once
          R >= sqrt(sigma/rho_bar)/Lambda.
  P2 [OS] The textbook counterexample in GR (Eardley-Smarr 1979, Christodoulou 1984): marginally bound
          Lemaitre-Tolman-Bondi dust with rho_0(r) = rho_c (1 - r^2/L^2), r <= L. Shells crash at
          t_c(r) = sqrt(2 r^3 / 9 M(r)), increasing outward, and the apparent horizon of shell r forms at
          t_AH(r) = t_c(r) - 4M(r)/3. For a cloud smaller than its free-fall scale every horizon forms
          after the central crash t_c(0): the central singularity is globally naked. For a large cloud
          of the same profile the outer shell is trapped first and the singularity is covered.
  P3 [OS] With KS's cap the centre of each naked cloud reaches rho = sigma at
          t* = t_c(0) (1 - sqrt(rho_c/sigma)) < t_c(0), with no shell trapped (2M/R < 1 everywhere): the
          ceiling is reached at a visible point, and the GR singularity at t_c(0) never forms. By P1 the visible ceiling region is
          below one cutoff length; anything denser and larger is already trapped.
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


sigma = 9 / 4
Lam = np.sqrt(6 * np.pi)

# ---------------------------------------------------------------- P1
print("P1  Ceiling-Flamm in mean-density form")
R, rb = sp.symbols("R rho_bar", positive=True)
two_M_over_R = 2 * (sp.Rational(4, 3) * sp.pi * rb * R ** 3) / R
check("at mean density sigma = 9/4, 2M/R = (Lambda R)^2 with Lambda^2 = 6 pi",
      sp.simplify(two_M_over_R.subs(rb, sp.Rational(9, 4)) - 6 * sp.pi * R ** 2) == 0)
Rtrap = sp.solve(sp.Eq(two_M_over_R, 1), R)[0]
check("trapped once R >= sqrt(sigma/rho_bar)/Lambda",
      sp.simplify(Rtrap - sp.sqrt(sp.Rational(9, 4) / rb) / sp.sqrt(6 * sp.pi)) == 0)

# ---------------------------------------------------------------- P2
print("P2  marginally bound LTB with a centrally peaked profile: the GR singularity is naked")


def cloud(rho_c, L):
    M = lambda r: 4 * np.pi * rho_c * (r ** 3 / 3 - r ** 5 / (5 * L ** 2))
    tc = lambda r: np.sqrt(2 * r ** 3 / (9 * M(r)))
    return M, tc, 1 / np.sqrt(6 * np.pi * rho_c)


# small clouds (L below the free-fall scale): every shell's horizon forms after the central crash
NAKED = [(1e-6, 100.0), (1e-10, 1e4), (1e-20, 1e9)]
ok_all, details = True, []
for rho_c, L in NAKED:
    M, tc, tc0 = cloud(rho_c, L)
    rs = L * np.linspace(1e-4, 1, 4000)
    t_ah = tc(rs) - 4 * M(rs) / 3
    ok_all &= bool(np.all(np.diff(tc(rs)) > 0)) and bool(np.all(t_ah > tc0))
    details.append(f"min(t_AH - t_c0)/t_c0 = {np.min(t_ah - tc0) / tc0:.1e}")
check("small clouds: shells crash later outward and every horizon forms after the central crash"
      " (globally naked in GR)", ok_all, "; ".join(details))
# a large cloud: the outer horizon forms first, so the same central singularity is covered
M, tc, tc0 = cloud(1e-6, 1e3)
check("a large cloud of the same profile: the outer shell is trapped before the central crash (covered)",
      tc(1e3) - 4 * M(1e3) / 3 < tc0)

# ---------------------------------------------------------------- P3
print("P3  KS's cap: the centre reaches sigma first, untrapped; no singularity")
import mpmath as mp
mp.mp.dps = 60
ok_all, details = True, []
for rho_c, L in NAKED:
    rc, Lm, sg = mp.mpf(rho_c), mp.mpf(L), mp.mpf(9) / 4
    M = lambda r: 4 * mp.pi * rc * (r ** 3 / 3 - r ** 5 / (5 * Lm ** 2))
    tc = lambda r: mp.sqrt(2 * r ** 3 / (9 * M(r)))
    tc0 = 1 / mp.sqrt(6 * mp.pi * rc)
    tstar = tc0 * (1 - mp.sqrt(rc / sg))
    Rf = lambda r: (mp.mpf(9) / 2 * M(r)) ** (mp.mpf(1) / 3) * (tc(r) - tstar) ** (mp.mpf(2) / 3)
    r0 = Lm * mp.mpf("1e-12")
    rho_centre = mp.diff(M, r0) / (4 * mp.pi * Rf(r0) ** 2 * mp.diff(Rf, r0))
    worst = max(2 * M(Lm * x) / Rf(Lm * x) for x in mp.linspace(mp.mpf("1e-6"), 1, 300))
    ok_all &= abs(rho_centre / sg - 1) < mp.mpf("1e-6") and worst < 1 and tstar < tc0
    details.append(f"rho_c={rho_c:g}: rho_centre/sigma = {float(rho_centre / sg):.8f}, max 2M/R = {float(worst):.2e}")
check("the centre reaches rho = sigma at t* < t_c(0) with every shell untrapped (three clouds)", ok_all,
      "; ".join(details))

print()
print(f"test_313: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
