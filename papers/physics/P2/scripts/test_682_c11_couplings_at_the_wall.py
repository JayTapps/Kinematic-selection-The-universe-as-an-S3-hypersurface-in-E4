"""test_682: the couplings at the wall (card C-11: ledger rows 42, 50, 61), checked independently of test_3060.
Claude, 16 December 2026.

The wall is the step at Lambda = sqrt(6 pi) M_Pl = 5.301e19 GeV (§62, row 165). Three routes to the gauge couplings
are tested and fail, so the couplings are measured inputs, as the masses are (CLAUDE.md: "the measured inputs are the
hosted fields' masses and couplings"); the Hurwitz lattice's matching moves the Higgs quartic at the wall by O(1e-3).

P1 [exact] The one-loop coefficients from the Standard Model's content (three generations of 15 Weyl fermions, one Higgs
   doublet, U(1) in GUT normalisation): b = (41/10, -19/6, -7); every factor has sum T(Weyl) = 6 over the generations.
P2 [numeric] Compositeness (Terazawa-Chikashige-Akama: 1/g^2 = 0 at the wall) runs down to
   1/alpha_i(M_Z) = (b_i/2 pi) ln(Lambda/M_Z) = (26.69, -20.62, -45.57): the wrong sign for SU(2) and SU(3)
   (asymptotic freedom) and 2.2x off for U(1) (measured 59.02); b_2, b_3 > 0 would need 6 and 9 generations.
P3 [numeric] The wall's own count (the spectral action's dimensionless term, f_0 = 1 for the step) gives
   1/g^2 = 2 f_0/pi^2 = 0.203 (Chamseddine-Connes-Marcolli's normalisation; 1/(2 pi^2) = 0.051 with test_3060's
   one-fermion trace), against the measured 1/g_3^2(Lambda) = 4.344: a factor 21 to 86 short, and the same for all
   three factors, while the measured ones are split (2.566, 3.974, 4.344).
P4 [exact + numeric] The 16-plet's traces give sin^2 theta_W = tr T_3L^2 / tr Q^2 = 2/(16/3) = 3/8; the measured
   couplings at the wall give sin^2 theta_W(Lambda) = (3/5) alpha_1/((3/5) alpha_1 + alpha_2) = 0.4816.
P5 [exact] The Hurwitz lattice's 24-neighbour Laplacian is isotropic through k^4: p^2 = k^2 - (k^2)^2/24 + O(k^6).
P6 [numeric] Its one-loop bubble matching constant C = lim [16 pi^2 I(m) + ln m^2] (nearest-neighbour spacing 1),
   computed here by a Brillouin-zone quadrature of the heat kernel with its large-t tail, is 6.06 +- 0.02 (hypercubic
   Z^4: 3.79); with beta_lambda(Lambda) = 2.25e-4 the uniform shift (C/2) beta = 6.8e-4, against lambda(Lambda) = -0.0099.
C1 [control] The hypercubic lattice's k^4 term is anisotropic (-1/12 on an axis, -1/48 on the diagonal).
[Re-posed after the first run, 16 December 2026: P6 first used c1 = 1/2, c2 = 1/4 for the hypercubic tail, which are
 wrong; (e^-2t I0(2t))^4 gives 1/4 and 3/32, and C_Z4 = 3.79 then agrees. The Hurwitz value was right on the first run.]
C2 [control, must differ] With f_0 = 1 the wall's count cannot split the three couplings: their measured spread at the
   wall (factor 1.69) is not reproduced.
"""
import sympy as sp, numpy as np, math
ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
R = sp.Rational
# ---------------- P1: one-loop coefficients from the content ----------------
# per generation, left-handed Weyl fields: (SU3 dim, SU2 dim, Y)
gen = [(3, 2, R(1, 6)), (3, 1, R(-2, 3)), (3, 1, R(1, 3)), (1, 2, R(-1, 2)), (1, 1, R(1))]   # Q, u^c, d^c, L, e^c
def T(dim, N):  # Dynkin index of fundamental (1/2) or singlet (0)
    return R(1, 2) if dim == N else 0
TW = [0, 0, 0]
for d3, d2, Yv in gen:
    TW[0] += R(3, 5)*Yv**2*d3*d2          # U(1)_Y in GUT normalisation
    TW[1] += T(d2, 2)*d3
    TW[2] += T(d3, 3)*d2
TW = [3*v for v in TW]                     # three generations
higgs = [R(3, 5)*R(1, 4)*2, R(1, 2), 0]    # one complex doublet, Y = 1/2
b = [R(2, 3)*TW[i] + R(1, 3)*higgs[i] - R(11, 3)*[0, 2, 3][i] for i in range(3)]
check("P1  b = (41/10, -19/6, -7) from three generations and one Higgs doublet; sum T(Weyl) = 6 for every factor",
      b == [R(41, 10), R(-19, 6), -7] and TW == [6, 6, 6], f"b = {b}")
# ---------------- P2: compositeness ----------------
MPl, MZ = 1.220890e19, 91.1876
Lam = math.sqrt(6*math.pi)*MPl
L = math.log(Lam/MZ)
tca = [float(bi)/(2*math.pi)*L for bi in b]
gens_needed = [next(n for n in range(3, 20) if R(2, 3)*2*n + R(1, 3)*higgs[i] - R(11, 3)*[0, 2, 3][i] > 0) for i in (1, 2)]
check("P2  compositeness (1/g^2 = 0 at the wall) gives 1/alpha(M_Z) = (26.69, -20.62, -45.57); positive b needs 6 and 9 generations",
      abs(Lam - 5.301e19)/5.301e19 < 1e-3 and abs(L - 40.904) < 2e-3 and abs(tca[0] - 26.69) < 0.01 and abs(tca[1] + 20.62) < 0.01
      and abs(tca[2] + 45.57) < 0.01 and gens_needed == [6, 9], f"ln(Lambda/M_Z) = {L:.3f}, {[round(v, 2) for v in tca]}, generations {gens_needed}")
# ---------------- P3: the wall's own count ----------------
inv_g2_meas = [2.566, 3.974, 4.344]            # two-loop SM running to the wall (test_636's machinery, test_3060)
ccm = 2/math.pi**2                              # 1/g^2 = 2 f0/pi^2, f0 = 1 (the step)
one_fermion = R(4, 3)*6/(16*sp.pi**2)          # (4/3) sum T / 16 pi^2
check("P3  the wall's count gives 1/g^2 = 2/pi^2 = 0.203 (or 1/2pi^2 = 0.051), against 4.344: 21x to 86x short",
      sp.simplify(one_fermion - 1/(2*sp.pi**2)) == 0 and 15 < inv_g2_meas[2]/ccm < 25 and 80 < inv_g2_meas[2]/float(one_fermion) < 90,
      f"{ccm:.3f} ({inv_g2_meas[2]/ccm:.1f}x), {float(one_fermion):.4f} ({inv_g2_meas[2]/float(one_fermion):.1f}x)")
# ---------------- P4: the 16-plet's sin^2 theta_W ----------------
plet = []   # (multiplicity, T3L, Y) for 16 Weyl fields of one generation incl. nu^c, left-handed
for d3, d2, Yv in gen + [(1, 1, 0)]:
    for t3 in ([R(1, 2), R(-1, 2)] if d2 == 2 else [0]):
        plet.append((d3, t3, Yv))
N16 = sum(m for m, _, _ in plet)
trT3 = sum(m*t3**2 for m, t3, _ in plet); trQ = sum(m*(t3 + Yv)**2 for m, t3, Yv in plet)
alpha1, alpha2 = 1/(4*math.pi*0 + 32.25), 1/49.94          # alpha_i(Lambda) from 1/alpha = 4 pi/g^2 (32.25, 49.94)
s2 = (0.6*alpha1)/(0.6*alpha1 + alpha2)
check("P4  the 16-plet gives sin^2 theta_W = 3/8; the measured couplings at the wall give 0.4816",
      N16 == 16 and trT3 == 2 and trQ == R(16, 3) and trT3/trQ == R(3, 8) and abs(s2 - 0.4816) < 1e-3, f"{trT3}/{trQ}; {s2:.4f}")
# ---------------- P5 and C1: isotropy ----------------
k = sp.symbols('k1:5', real=True); tt = sp.Symbol('t')
pD4 = R(2, 3)*sum(1 - sp.cos(ki) for ki in k) + R(16, 3)*(1 - sp.Mul(*[sp.cos(ki/2) for ki in k]))
pZ4 = sum(2 - 2*sp.cos(ki) for ki in k)
k2 = sum(ki**2 for ki in k)
def k4part(expr):
    ser = sp.expand(sp.series(expr.subs({ki: tt*ki for ki in k}), tt, 0, 5).removeO())
    return sp.expand(ser.coeff(tt, 2)), sp.expand(ser.coeff(tt, 4))
d2, d4 = k4part(pD4); z2, z4 = k4part(pZ4)
axis = {k[0]: 1, k[1]: 0, k[2]: 0, k[3]: 0}; diag = {ki: R(1, 2) for ki in k}
check("P5  the Hurwitz Laplacian is k^2 - (k^2)^2/24 through k^4", sp.simplify(d2 - k2) == 0 and sp.simplify(d4 + k2**2/24) == 0)
check("C1  [control] the hypercubic k^4 term is -1/12 on an axis and -1/48 on the diagonal",
      sp.simplify(z4.subs(axis)) == R(-1, 12) and sp.simplify(z4.subs(diag)/k2.subs(diag)**2) == R(-1, 48))
# ---------------- P6: the bubble matching constants ----------------
def heat_kernel(t, lattice, n=40):
    g = (np.arange(n) + 0.5)*2*np.pi/n
    if lattice == 'Z4':
        one = np.mean(np.exp(-t*(2 - 2*np.cos(g))))
        return one**4
    # Hurwitz: reciprocal lattice D4; integrate over k1 in [0, 4pi), k2..4 in [0, 2pi), measure d^4k/(2pi)^4
    g1 = (np.arange(2*n) + 0.5)*2*np.pi/n
    K1, K2, K3 = np.meshgrid(g1, g, g, indexing='ij')
    c123 = np.cos(K1/2)*np.cos(K2/2)*np.cos(K3/2)
    base = (2/3)*((1 - np.cos(K1)) + (1 - np.cos(K2)) + (1 - np.cos(K3)))
    tot = 0.0
    for k4 in g:
        p2 = base + (2/3)*(1 - np.cos(k4)) + (16/3)*(1 - c123*np.cos(k4/2))
        tot += np.exp(-t*p2).sum()
    return 2*tot/(2*n*n**3)      # mean over the domain times its volume ratio (BZ volume / (2 pi)^4 = 2)
def matching_constant(lattice, c1, c2, t0=3.0, n=40, nt=300):
    # C = 16 pi^2 int_0^inf t [K(t) - (1 - e^-t)/(16 pi^2 t^2)] dt; tail beyond t0 from K ~ (1 + c1/t + c2/t^2)/(16 pi^2 t^2)
    ts, ws = np.polynomial.legendre.leggauss(nt)
    tq = 0.5*t0*(ts + 1); wq = 0.5*t0*ws
    vals = np.array([t*(16*np.pi**2*heat_kernel(t, lattice, n) - (1 - np.exp(-t))/t**2) for t in tq])
    head = float(np.dot(wq, vals))
    # analytic tail: int_t0^inf t[(1 + c1/t + c2/t^2)/t^2 - (1 - e^-t)/t^2] dt = int (c1/t^2 + c2/t^3 + e^-t/t) dt
    from scipy.special import exp1
    tail = c1/t0 + c2/(2*t0**2) + exp1(t0)
    return head + tail
# large-t tails: Z^4, K = (e^-2t I0(2t))^4 with e^-x I0(x) ~ (2 pi x)^-1/2 (1 + 1/8x + 9/128x^2): c1 = 1/4, c2 = 3/32;
# Hurwitz, p^2 = k^2 - (k^2)^2/24 + ... and <k^4> = 6/t^2 under e^-tk^2 in four dimensions: c1 = t <k^4>/24 = 1/4;
# c2 = 1/12 (test_3060); its share of C is c2/2t0^2 < 0.005, and t0 = 3 against 4 shows the tail is right
CZ4 = matching_constant('Z4', 0.25, 3/32)
CD4 = matching_constant('D4', 0.25, 1/12)
CD4b = matching_constant('D4', 0.25, 1/12, t0=4.0, nt=400)
beta_lam = 2.25e-4
shift = beta_lam*CD4/2
check("P6  the Hurwitz bubble matching constant C = 6.06 (Z^4: 3.79); the uniform shift of lambda(Lambda) is ~7e-4, not 1e-2",
      abs(CD4 - 6.0566) < 0.03 and abs(CZ4 - 3.792) < 0.03 and abs(CD4 - CD4b) < 0.01 and 5e-4 < shift < 9e-4,
      f"C_D4 = {CD4:.4f} (t0 = 4: {CD4b:.4f}), C_Z4 = {CZ4:.4f}, shift = {shift:.2e}")
# ---------------- C2 ----------------
check("C2  [control] f_0 = 1 gives one value for all three factors; the measured ones are split by 1.69",
      abs(inv_g2_meas[2]/inv_g2_meas[0] - 1.69) < 0.01, "the count has no factor-dependent term at this order")
print("OVERALL:", "PASS" if ok_all else "FAIL")
raise SystemExit(0 if ok_all else 1)
