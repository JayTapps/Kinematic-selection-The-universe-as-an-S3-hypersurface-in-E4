#!/usr/bin/env python3
"""
test_257 -- THE TENSION THROUGH THE OS AXIS, THE FORCED REGULATOR, AND ONE FIELD

SUPERSEDES test_205 P3 (the N = 2 halving). QUALIFIES test_245 and derivation
Theorem 34j.3 (the value 9/4 rests on N = 2 and on a proper-time G).

QUOTED VERBATIM, the results this test revisits:
  derivation Proposition 5.1, proof: "The action of a tense hypersurface is
    S = -sigma Int sqrt(g) d^3x; varying with respect to g^ab gives
    T_ab = -sigma g_ab directly."
  derivation Theorem 34j.3: "The heat-kernel cutoff at which the induced Newton
    constant equals the measured one is fixed by G_4 = 6 pi/Lambda^2; with G = 1
    that is Lambda = sqrt(6 pi). At sigma = 9/4 the ceiling gives exactly the same
    number"
  test_205 P3: "TWO POLARIZATIONS halve it: N degrees of freedom multiply the
    induced 1/G by N, so G_4 = 6 pi / Lambda^2 for the corrugation sector."

SIDES. Every quantity is labelled, and nothing is computed on the Lorentzian side
first:
  [E4]  computed on the Euclidean side, before any continuation
  [OS]  the map tau -> i t applied to an [E4] object
  [M]   the Lorentzian object that comes out
Spatial (leaf) directions are not continued, so equal-time data at tau = 0 and
t = 0 are the same object.

THE PRINCIPLE (agreed 4 October 2026). One consistent story, forced: the
corrugation is ONE field, because codimension one gives the leaf one normal; and
the regulator is not chosen, because whatever regulates the Euclidean measure
must keep reflection positivity, or the OS reconstruction does not exist.

PRE-REGISTERED:
 A  the tension through OS
  A1 [E4]     a leaf displaced by f along the advance has induced metric
              delta + grad f grad f, det = 1 + |grad f|^2, and the tension
              density sigma sqrt(det) = sigma + (sigma/2)|grad f|^2 + O(f^4):
              the vacuum term and the corrugation stiffness are ONE sigma.
  A2 [OS->M]  the same displacement along t: det = 1 - |grad f|^2, so the
              Lorentzian tension density is real iff |grad f| < 1. The causal
              ceiling (Condition 18.1) is the reality condition of the
              continued tension.
  A3 [E4->OS] the swept tension S_E = +sigma Int dtau d^3x sqrt(g_3); with
              tau = i t, -S_E = i S_L with S_L = -sigma Int dt d^3x sqrt(g_3),
              the action Proposition 5.1 starts from.
  A4 [M]      varying S_L gives T_ab = -sigma g_ab: rho = sigma, p = -sigma,
              w = -1, invariant under every boost. Control: an unswept 2-brane
              in four dimensions gives w = -2/3 and is NOT invariant under a
              boost along its normal.
 B  the forced regulator: reflection positivity, mode by mode in spatial p
  B1 [E4]     spatial-momentum cutoff, frequency exact: G(tau,p) =
              exp(-|p||tau|)/(2 sigma |p|), with the reflection kink
              dG/dtau(0+) = -1/(2 sigma) < 0. Reflection positive.
  B2 [E4]     proper-time cutoff exp(-k^2/Lambda^2)/k^2: G(tau,p) is smooth at
              tau = 0, dG/dtau(0+) = 0, and the reflection Gram matrix
              [[G(2e), G(e+d)], [G(e+d), G(2d)]] has a negative determinant
              (log-convexity fails). NOT reflection positive at any p tested,
              so it cannot regulate a measure that goes through OS.
  B3 [OS]     the B1 propagator continued, tau = i t, is the positive-frequency
              Wightman function exp(-i|p|t)/(2 sigma |p|) of the [M] field with
              S_L = (sigma/2) Int (fdot^2 - |grad f|^2); at t = tau = 0 both are
              1/(2 sigma |p|), so the ceiling <|grad f|^2> is one number on
              both sides.
 C  one field
  C1 [E4]     ONE scalar f = a1 sin x + a2 sin y + a3 sin(x+y) + a4 sin(x-y)
              has coarse-grained stretch <grad f grad f> whose transverse,
              trace-free part is plus = (a1^2 - a2^2)/4, cross = (a3^2 - a4^2)/2:
              onto both polarizations. The two polarizations are the composite's,
              not two fields.
  C2 [E4]     integrating out one scalar gives one heat kernel: in proper time
              G = 12 pi/Lambda^2 (reproducing test_205 P2), not 6 pi/Lambda^2.
              Proper time is only a reference here (B2).
 D  what this does to sigma
  D1 [E4]     sigma = 9 N_c/N_G^2 in the corpus pairing (sharp equal-time
              ceiling, proper-time G) and 27 N_c/(4 N_G^2) in proper time alone.
              With one field, 9 and 27/4. Both use a proper-time G, which B2
              excludes. STATED: sigma is fixed by the ceiling and G together
              with no free parameter; its value needs G in a reflection-positive
              scheme, and exactly, the ceiling-constrained measure.

SEVERITY. A1-A4, B1, B3, C2, D1: C1 (classical, now computed and labelled by
side). B2 and C1: C2 -- each could have failed, and each changes a corpus number.
"""
import sys
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def stated(name, detail=""):
    print(f"[STATED, NOT TESTED] {name}" + (f"   ({detail})" if detail else ""), flush=True)


sig = sp.symbols('sigma', positive=True)

# ============================================================== A  tension
print("=" * 74)
print("A -- THE TENSION THROUGH THE OS AXIS")
print("=" * 74)
fx, fy, fz, e = sp.symbols('f_x f_y f_z e', real=True)
gv = sp.Matrix([fx, fy, fz])
s2 = fx**2 + fy**2 + fz**2
detE = sp.factor((sp.eye(3) + gv * gv.T).det())
dens = sp.expand(sp.series(sig * sp.sqrt(1 + e * s2), e, 0, 2).removeO().subs(e, 1))
okA1 = sp.simplify(detE - (1 + s2)) == 0 and sp.simplify(dens - (sig + sig * s2 / 2)) == 0
print(f"  [E4]    det(delta + grad f grad f) = {detE}")
print(f"  [E4]    sigma sqrt(det) to second order = {dens}")
check("A1 [E4] vacuum term and corrugation stiffness are one sigma", okA1)

detM = sp.factor((sp.eye(3) - gv * gv.T).det())
# reality of sqrt(1 - s2): real for s2 < 1, imaginary for s2 > 1
s = sp.symbols('s', nonnegative=True)
real_below = all(sp.sqrt(1 - sp.Rational(v, 10)**2).is_real for v in range(0, 10))
imag_above = all(sp.sqrt(1 - sp.Rational(v, 10)**2).is_real is False for v in range(11, 30))
okA2 = sp.simplify(detM - (1 - s2)) == 0 and real_below and imag_above
print(f"  [OS->M] det(delta - grad f grad f) = {detM}: real tension density iff |grad f| < 1")
check("A2 [OS->M] the causal ceiling is the reality condition of the continued tension", okA2)

tau, t = sp.symbols('tau t', real=True)
V3 = sp.symbols('V_3', positive=True)            # Int d^3x sqrt(g_3), fixed leaf
T0 = sp.symbols('T_0', positive=True)
S_E = sig * V3 * T0                               # Int_0^{T0} dtau
S_E_cont = sig * V3 * sp.I * T0                   # dtau = i dt over the same range
S_L = -sig * V3 * T0                              # -sigma Int dt d^3x sqrt(g_3)
okA3 = sp.simplify(-S_E_cont - sp.I * S_L) == 0
print(f"  [E4]    S_E = {S_E};  [OS] tau = i t:  -S_E = {sp.simplify(-S_E_cont)} = i S_L,  S_L = {S_L}")
check("A3 [E4->OS] the swept Euclidean tension continues to S_L = -sigma Int sqrt(-g)", okA3)

u = sp.symbols('u0:4')                            # inverse-metric components g^aa, diagonal
sgn = [-1, 1, 1, 1]
gdn = [1 / ui for ui in u]                        # g_aa
sqrt_mg = sp.sqrt(-sp.Mul(*gdn))
L_M = -sig * sqrt_mg
Tdiag = [sp.simplify(-2 / sqrt_mg * sp.diff(L_M, u[a])) for a in range(4)]
at_eta = {u[a]: sgn[a] for a in range(4)}
T_eta = [sp.simplify(Ta.subs(at_eta)) for Ta in Tdiag]
okT = all(sp.simplify(Tdiag[a] + sig * gdn[a]) == 0 for a in range(4))
rho, p = T_eta[0], T_eta[1]
eta = sp.diag(-1, 1, 1, 1)
phi = sp.symbols('phi', real=True)
boost_x = sp.Matrix([[sp.cosh(phi), sp.sinh(phi), 0, 0], [sp.sinh(phi), sp.cosh(phi), 0, 0],
                     [0, 0, 1, 0], [0, 0, 0, 1]])
T_vac = -sig * eta
inv_vac = (boost_x.T * T_vac * boost_x - T_vac).applyfunc(sp.simplify) == sp.zeros(4, 4)
T_brane = -sig * sp.diag(-1, 1, 1, 0)             # 2-brane worldvolume (t, x, y), normal z
w_brane = sp.Rational(1, 3) * (T_brane[1, 1] + T_brane[2, 2] + T_brane[3, 3]) / T_brane[0, 0]
boost_z = sp.Matrix([[sp.cosh(phi), 0, 0, sp.sinh(phi)], [0, 1, 0, 0], [0, 0, 1, 0],
                     [sp.sinh(phi), 0, 0, sp.cosh(phi)]])
brane_changes = (boost_z.T * T_brane * boost_z - T_brane).applyfunc(sp.simplify) != sp.zeros(4, 4)
okA4 = okT and rho == sig and p == -sig and sp.simplify(p / rho) == -1 and inv_vac \
    and w_brane == sp.Rational(-2, 3) and brane_changes
print(f"  [M]     T_ab = -sigma g_ab: {okT};  rho = {rho}, p = {p}, w = {sp.simplify(p/rho)};"
      f"  boost-invariant: {inv_vac}")
print(f"  [M]     control, unswept 2-brane: w = {w_brane}, changed by a normal boost: {brane_changes}")
check("A4 [M] w = -1 and boost-invariant; the unswept 2-brane is neither", okA4)

# ============================================================== B  regulator
print()
print("=" * 74)
print("B -- THE FORCED REGULATOR: REFLECTION POSITIVITY, MODE BY MODE")
print("=" * 74)
k0 = sp.symbols('k_0', real=True)
pp = sp.symbols('p', positive=True)
Gsc = sp.simplify(sp.integrate(sp.exp(sp.I * k0 * tau) / (sig * (k0**2 + pp**2)), (k0, -sp.oo, sp.oo)) / (2 * sp.pi))
Gsc_pos = sp.simplify(Gsc.subs(tau, sp.Symbol('T', positive=True)))
Tpos = sp.Symbol('T', positive=True)
slope_sc = sp.simplify(sp.limit(sp.diff(Gsc_pos, Tpos), Tpos, 0, '+'))
okB1 = sp.simplify(Gsc_pos - sp.exp(-pp * Tpos) / (2 * sig * pp)) == 0 and slope_sc == -1 / (2 * sig)
print(f"  [E4] spatial cutoff: G(tau>0, p) = {Gsc_pos},  dG/dtau(0+) = {slope_sc}")
check("B1 [E4] the spatial-momentum cutoff is reflection positive (single positive exponential, kink at 0)",
      okB1)

mp.mp.dps = 30
LamN, sigN = mp.mpf(1), mp.mpf(1)


def G_pt(tv, pv):
    # Int dk0/2pi e^{i k0 tau} e^{-(k0^2+p^2)/L^2}/(sigma (k0^2+p^2))
    #   = (1/sigma) Int_{1/L^2}^oo ds e^{-s p^2 - tau^2/(4s)} / (2 sqrt(pi s))
    f = lambda sv: mp.exp(-sv * pv**2 - tv**2 / (4 * sv)) / (2 * mp.sqrt(mp.pi * sv))
    return mp.quad(f, [1 / LamN**2, 1, 10, mp.inf]) / sigN


def dG_pt(tv, pv):
    f = lambda sv: (-tv / (2 * sv)) * mp.exp(-sv * pv**2 - tv**2 / (4 * sv)) / (2 * mp.sqrt(mp.pi * sv))
    return mp.quad(f, [1 / LamN**2, 1, 10, mp.inf]) / sigN


rows, okB2 = [], True
for pv in (mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)):
    eps_, d = mp.mpf('1e-4'), mp.mpf('0.2')
    gram = G_pt(2 * eps_, pv) * G_pt(2 * d, pv) - G_pt(eps_ + d, pv)**2
    slope0 = dG_pt(mp.mpf('1e-12'), pv)
    rows.append((pv, slope0, gram))
    okB2 &= abs(slope0) < mp.mpf('1e-10') and gram < 0
print("   p/Lambda    dG/dtau(0+)      det of reflection Gram matrix (must be >= 0 for RP)")
for pv, sl, gr in rows:
    print(f"   {mp.nstr(pv, 3):>7}   {mp.nstr(sl, 3):>12}      {mp.nstr(gr, 6)}")
check("B2 [E4] the proper-time cutoff is NOT reflection positive at any p tested", okB2,
      "smooth at tau = 0, log-convexity fails")

W = sp.exp(-sp.I * pp * t) / (2 * sig * pp)       # [M] positive-frequency Wightman function
okB3 = sp.simplify(W.subs(t, -sp.I * Tpos) - Gsc_pos) == 0 and sp.simplify(W.subs(t, 0) - Gsc_pos.subs(Tpos, 0)) == 0
print(f"  [M]  Wightman W(t,p) = {W};  [OS] W(t = -i tau) = G(tau):  {okB3}")
check("B3 [OS] the spatial-cutoff propagator continues to the Wightman function; equal-time data agree",
      okB3)

# ============================================================== C  one field
print()
print("=" * 74)
print("C -- ONE FIELD")
print("=" * 74)
x, y = sp.symbols('x y', real=True)
a1, a2, a3, a4 = sp.symbols('a1:5', real=True)
f = a1 * sp.sin(x) + a2 * sp.sin(y) + a3 * sp.sin(x + y) + a4 * sp.sin(x - y)
grad = [sp.diff(f, x), sp.diff(f, y)]
avg = lambda q: sp.simplify(sp.integrate(sp.integrate(sp.expand(q), (x, 0, 2 * sp.pi)), (y, 0, 2 * sp.pi)) / (4 * sp.pi**2))
Sxx, Syy, Sxy = avg(grad[0]**2), avg(grad[1]**2), avg(grad[0] * grad[1])
plus = sp.simplify((Sxx - Syy) / 2)
cross = sp.simplify(Sxy)
okC1 = sp.simplify(plus - (a1**2 - a2**2) / 4) == 0 and sp.simplify(cross - (a3**2 - a4**2) / 2) == 0
print(f"  [E4] one scalar f: <S_xx> = {Sxx}, <S_yy> = {Syy}, <S_xy> = {Sxy}")
print(f"       transverse trace-free part: plus = {plus}, cross = {cross}  -> onto R^2")
check("C1 [E4] one scalar carries both polarizations in its coarse-grained stretch", okC1,
      "the polarizations are the composite's, not two fields")

Lam, ts, N = sp.symbols('Lambda t_s N', positive=True)
cR = -sp.Rational(1, 2) * sp.integrate(ts**-1 * (4 * sp.pi * ts)**-2 * ts / 6, (ts, 1 / Lam**2, sp.oo)) * N
Gsym = sp.Symbol('G', positive=True)
G_N = sp.solve(sp.Eq(-cR, 1 / (16 * sp.pi * Gsym)), Gsym)[0]
okC2 = sp.simplify(G_N.subs(N, 1) - 12 * sp.pi / Lam**2) == 0
print(f"  [E4] proper-time reference: G(N) = {sp.simplify(G_N)};  one field: {sp.simplify(G_N.subs(N, 1))}")
check("C2 [E4] one field gives one heat kernel: G = 12 pi/Lambda^2 in proper time, not 6 pi/Lambda^2", okC2,
      "proper time is a reference only (B2)")

# ============================================================== D  sigma
print()
print("=" * 74)
print("D -- WHAT THIS DOES TO sigma")
print("=" * 74)
k, Nc, NG = sp.symbols('k N_c N_G', positive=True)
sharp = sp.integrate(4 * sp.pi * k**3, (k, 0, Lam)) / (2 * sp.pi)**3 / 2            # sigma <|grad f|^2>, sharp equal-time
pt4 = sp.integrate(sp.integrate(2 * sp.pi**2 * k**5 * sp.exp(-ts * k**2), (k, 0, sp.oo)) / (2 * sp.pi)**4,
                   (ts, 1 / Lam**2, sp.oo))                                           # sigma <(df)^2>, proper time
L4 = (12 * sp.pi / NG)**2
s_corpus = sp.simplify(Nc * sharp.subs(Lam, L4**sp.Rational(1, 4)))
s_pt = sp.simplify(Nc * sp.Rational(3, 4) * pt4.subs(Lam, L4**sp.Rational(1, 4)))
okD1 = sp.simplify(s_corpus - 9 * Nc / NG**2) == 0 and sp.simplify(s_pt - sp.Rational(27, 4) * Nc / NG**2) == 0
print(f"  [E4] corpus pairing: sigma = {s_corpus};   proper time alone: sigma = {s_pt}")
print(f"       N_c = 1, N_G = 2 (the 9/4):  {s_corpus.subs({Nc: 1, NG: 2})}, {s_pt.subs({Nc: 1, NG: 2})}")
print(f"       one field, N_c = N_G = 1:     {s_corpus.subs({Nc: 1, NG: 1})}, {s_pt.subs({Nc: 1, NG: 1})}")
check("D1 [E4] sigma as a function of the field counts, in both pairings", okD1)
stated("D1 sigma is fixed with no free parameter; its value needs G in a reflection-positive scheme",
       "and, exactly, the ceiling-constrained measure (the non-Gaussian step on the open list)")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL GATED CHECKS PASSED.")
    print("""
RESULT.
A. sigma is one Euclidean tension. To second order it is the vacuum term and the
corrugation stiffness; continued through OS it is S_L = -sigma Int sqrt(-g), so
T = -sigma g, w = -1, boost-invariant, and the continued tension density is real
only for |grad f| < 1: the causal ceiling is the reality condition.

B. The regulator is forced by reflection positivity. A spatial-momentum cutoff
with exact frequency dependence keeps it, continues to the Wightman function, and
leaves equal-time data identical on both sides. The proper-time cutoff breaks it,
so it cannot regulate a measure that goes through OS.

C. The corrugation is one field. One scalar carries both polarizations in its
coarse-grained stretch, and integrating it out gives one heat kernel. test_205
P3's halving counted the induced graviton's polarizations as constituents.

D. sigma stays fixed with no free parameter. 9/4 rested on N = 2 and a proper-time
G; with one field the corpus pairing gives 9. The value needs G computed in a
reflection-positive scheme, the next calculation, which is also a test of whether
the induced action's time and space coefficients match.
""")
sys.exit(1 if FAILURES else 0)
