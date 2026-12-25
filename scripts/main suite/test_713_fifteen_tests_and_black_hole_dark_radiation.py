"""test_713 -- filed from P13's p13_checks, whose result numbers it uses.

P13 checks: what rests on what, the fifteen tests, and dark radiation from early black holes.

Power radiated by a Schwarzschild hole per massless field, M^2 P in Planck units (test_654, which computes the greybody factors and
reproduces Page 1976): one real scalar 7.44e-5; photons (both helicities) 3.37e-5; gravitons (both) 3.84e-6; one
two-component neutrino, per helicity state, 4.09e-5. A KS hole radiates both of gravity's fields: the corrugation, one scalar, and the
metric's own massless quantum of helicity two (derivation Remark 34k.4 and Proposition 41.3; test_707 P9).

Checks
 P1 the list: 57 things standard physics assumes and the programme derives, each tagged with the part or parts of the stage it is derived
    from; every part carries at least six of them, every one of the first fourteen tests names
    a part, and the fifteenth names two, the closed leaf and its advance
 P2 the powers agree with the independent set of MacGibbon (1991), 0.267, 0.060, 0.147, 0.007 per degree of freedom, within 3%
 P3 a hole hotter than every known particle: against the known particles' power the corrugation's is 0.0174, the two helicities' 0.0009
    and both together 0.0183, twenty times general relativity's
 P4 holes that dominated: Delta N_eff = 0.053 (T_RH above 100 GeV) to 0.113 (4 MeV) with both, 0.0026 to 0.0056 in general relativity;
    the scalar's part is the published range, 0.05 to 0.11 (Hussein, Krnjaic and Verner 2026)
 P5 a hole that ends at 4 MeV has about 5e8 g; Delta N_eff passes the 95% limit 0.107 at T_RH = 31 MeV, about 1.3e8 g
 P6 the lifetime against general relativity's: 0.335 colder than every neutrino mass, 0.79 with three massless neutrinos, 0.89 for a hole
    ending today (its first mass 3.5% larger), 0.98 at the hottest
 P7 numbers quoted in the table: (E/Lambda)^4 at 1e20 eV; the echo delay of a wall one cutoff length from a 30 solar-mass horizon
Controls
 C1 a second scalar would put the lower end above 0.10; general relativity's two helicities stay below 0.006
 C2 counting neutrinos per species pair instead of per helicity state moves the share by more than half, so the count matters
 C3 the 0.335 ratio applied to a hole ending today would be wrong by a factor 2.6
"""
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

L, H, T, W, P = 'closed leaf', 'advance', 'turn', 'field and wall', 'positive measure'
LIST = [
    # spacetime and relativity
    ('Lorentzian signature', [T]), ('Lorentz invariance and one c', [T]), ('the mass shell', [T]),
    ('time dilation and velocity addition', [T]), ('an arrow of time', [H]), ('i and the Wick rotation', [T]),
    ('mass as a parameter', [H]), ('the spectrum condition', [P]),
    # gravity
    ("Einstein's equations and G", [W]), ('a graviton to quantize', [W]), ('two spin-2 polarizations of waves', [W]),
    ('waves at c with G', [W]), ('free fall on geodesics', [H]), ('PPN beta = gamma = 1', [H]), ('G independent of matter', [W]),
    ('no Planck-scale vacuum energy', [W]), ('positive mass', [H, L]), ('causal matter', [T]),
    # cosmology
    ('cosmological term, w = -1', [L, W]), ('closed space', [L]), ('isotropy at the start', [L]), ('a low-entropy start', [L]),
    ('trivial topology', [L]), ('no rotating universe', [H]), ('no vorticity', [H]), ('no singular beginning', [L]),
    ('the Bunch-Davies state', [L, P]), ('the Casimir energy', [L]),
    # black holes and thermodynamics
    ('Hawking and Unruh temperatures', [T]), ('entropy A/4G', [W]), ('first and second laws', [L]), ('no information loss', [W]),
    ('no singularities', [W]), ('cosmic censorship', [W]), ('a smooth horizon', [T]),
    # quantum theory
    ('Hilbert space, positive energy', [P]), ('the Schroedinger equation', [H]), ('the Born rule and one outcome', [H, P]),
    ('no collapse postulate', [H]), ('the uncertainty bound', [P]), ('the quantum potential', [P]),
    ("Tsirelson's bound, no signalling", [H]), ('entanglement by gravity', [H, W]),
    # fields and particles
    ('identical particles are bosons or fermions', [L]),
    ('CPT and spin-statistics', [T, P]), ('theta-bar = 0, no axion', [P]), ('gauge group, charges, one doublet', [L]),
    ('a neutral universe', [L]), ('no net magnetic or NUT charge', [L]), ('one chirality', [H]), ('sign of the baryon asymmetry', [H]),
    ('a gauge gap', [L]), ('the Yang-Mills measure', [L, W]), ('the regulator', [W]), ('Lorentz invariance after loops', [W]),
    ('the neutrino phase', [T]), ('Fermi pressure on curved space', [L]),
]
TESTS = [('open space', L), ('homogeneous anisotropy', L), ('a space with loops', L), ('net electric or magnetic charge', L),
         ('a rotating universe', H), ('no entanglement by gravity', H), ('collapse radiation', H),
         ('CPT violation', T), ('echoes', T), ('a primordial state other than Bunch-Davies', P),
         ('a neutron moment from theta-bar', P), ('an elementary axion or CP-odd Higgs', P), ('w < -1', P),
         ('Lorentz violation to dimension six', W)]
BOTH = [('an expansion that will end', (L, H))]                    # test 15 rests on two parts together

SC, PH, GR, NU = 7.44e-5, 3.37e-5, 3.84e-6, 4.09e-5
MB = dict(s=.267, v=.060, f=.147, fc=.142, g=.007)
FAILS = []


def check(n, ok, t):
    print(f"[{'PASS' if ok else 'FAIL'}] {n}: {t}")
    if not ok:
        FAILS.append(n)


def hot(nu=NU):
    """Every known particle massless: 4 scalars, 12 vectors, 6 neutral and 84 charged fermion states (charged: MacGibbon's 0.142/0.147)."""
    return 4 * SC + 12 * PH + 6 * nu + 84 * nu * MB['fc'] / MB['f']


def dneff(share, g):
    return share * (3.044 + 8 / 7 * (11 / 4)**(4 / 3)) * (g / 3.363) * (3.909 / g)**(4 / 3)


def main():
    parts = [L, H, T, W, P]
    n = {p: sum(p in t for _, t in LIST) for p in parts}
    m = {p: sum(p == t for _, t in TESTS) for p in parts}
    check('P1', len(LIST) == 57 and min(n.values()) >= 6 and len(TESTS) == 14 and len(TESTS + BOTH) == 15 and min(m.values()) >= 1,
          f"{len(LIST)} items; derived from each part {n}; tests {m}, and one on the closed leaf and its advance together")
    u = 2 * MB['v'] / PH
    r = [SC * u / MB['s'], NU * u / MB['f'], GR / 2 * u / MB['g']]
    check('P2', all(abs(x - 1) < .03 for x in r), "scalar, neutrino, graviton against MacGibbon's, photon as the unit: " + ', '.join(f'{x:.3f}' for x in r))
    h = hot()
    a, b = SC / h, GR / h
    both = a + b
    check('P3', abs(a - .0174) < 2e-4 and abs(both - .0183) < 2e-4 and abs(both / b - 20.4) < .1,
          f"corrugation {a:.4f}, two helicities {b:.5f}, both {both:.4f}; {both/b:.1f} times general relativity's")
    g = (106.75, 10.75)
    k, q, o = ([dneff(z, x) for x in g] for z in (both, b, a))
    check('P4', abs(k[0] - .053) < .001 and abs(k[1] - .113) < .001 and max(q) < .006 and abs(o[0] - .050) < .001 and abs(o[1] - .108) < .001,
          f"KS {k[0]:.4f} to {k[1]:.4f}; general relativity {q[0]:.4f} to {q[1]:.4f}; the scalar alone {o[0]:.4f} to {o[1]:.4f}")

    def TRH(M, gs=10.75):
        t = (M / 2.176e-5)**3 / (3 * (h + SC + GR)) * 5.391e-44
        HH = 2 / (3 * t) * 5.391e-44
        return (HH**2 * 3 / (8 * np.pi) / (np.pi**2 / 30 * gs))**.25 * 1.2209e22   # MeV

    def held(m, T, s):   # energy density of a gas of mass m over a massless one; s = +1 fermions, -1 bosons
        z = m / T
        return quad(lambda y: y * y * np.hypot(y, z) / (np.exp(np.hypot(y, z)) + s), 0, 60)[0] / (np.pi**4 / 15 * (7 / 8 if s > 0 else 1))

    def gstar(T):        # photons, electrons, neutrinos, muons, pions, kaons as free gases; good below about 100 MeV
        return 2 + 3.5 * held(.511, T, 1) + 5.25 + 3.5 * held(105.66, T, 1) + 3 * held(137.3, T, -1) + 4 * held(495., T, -1)
    M4 = brentq(lambda M: TRH(M) - 4, 1e7, 1e10)
    Tc = brentq(lambda T: dneff(both, gstar(T)) - .107, 5, 100)
    Mc = brentq(lambda M: TRH(M, gstar(Tc)) - Tc, 1e6, 1e10)
    check('P5', 4e8 < M4 < 7e8 and abs(Tc - 31.4) < 1 and abs(Mc / 1.32e8 - 1) < .03,
          f"T_RH = 4 MeV at M = {M4:.2e} g; Delta N_eff = 0.107 at T_RH = {Tc:.1f} MeV (g* = {gstar(Tc):.1f}), M = {Mc:.2e} g")

    def ratio(o):
        return (o + GR) / (o + SC + GR)

    def f(M):   # MacGibbon 1991, eq. 7, gravitons left out; T in GeV
        t, e = 1.06e13 / M, np.exp
        return 1.569 + .569 * (e(-.0234 / t) + 6 * e(-.066 / t) + 3 * e(-.11 / t) + e(-.394 / t) + 3 * e(-.413 / t) + 3 * e(-1.17 / t)
                               + 3 * e(-22 / t) + .963 * e(-.10 / t))

    def life(M, ex):
        return quad(lambda x: x * x / (f(x * 1e14) + ex), 1e-4, M / 1e14, limit=400)[0] * 1e42 / 5.34e25
    age = 13.8e9 * 3.156e7
    m1 = brentq(lambda M: life(M, GR * u) - age, 1e14, 2e15)
    m2 = brentq(lambda M: life(M, (SC + GR) * u) - age, 1e14, 2e15)
    now = life(m1, (SC + GR) * u) / life(m1, GR * u)
    v = [ratio(PH), ratio(PH + 6 * NU), now, ratio(h)]
    check('P6', np.allclose(v, [.335, .792, .89, .983], atol=.004), f"{', '.join(f'{x:.3f}' for x in v)}; a hole ending today began at {m2:.3g} g for {m1:.3g} g in GR, {100*(m2/m1-1):.1f}% more")
    lv = (1e20 / 5.30e28)**4
    G, x = 30 * 4.925e-6, 30 * 1.989e33 / 2.176e-5
    echo = 8 * G * np.log(4 * x * np.sqrt(6 * np.pi)) + 2 * G * (1 - 2 * np.log(2))
    check('P7', abs(lv / 1.27e-35 - 1) < .01 and abs(echo - .11) < .002, f"(E/Lambda)^4 = {lv:.2e}; echo delay {echo:.3f} s")
    check('C1', dneff(2 * a + b, g[0]) > .10 and max(q) < .006, f"two scalars: {dneff(2*a+b, g[0]):.3f} to {dneff(2*a+b, g[1]):.3f}")
    w = SC / hot(NU / 2)
    check('C2', w / a > 1.5, f"share would be {w:.4f}")
    check('C3', now / ratio(PH) > 2.5, f"{now/ratio(PH):.2f}")
    if '--table' in sys.argv:
        print('\n| derived in place of an assumption | rests on |\n|---|---|')
        for s, t in LIST:
            print(f"| {s} | {', '.join(t)} |")
    print("\nALL PASS" if not FAILS else f"\nFAILED: {FAILS}")
    return bool(FAILS)


if __name__ == '__main__':
    sys.exit(main())
