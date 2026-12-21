"""x16 -- (I) Gemini's extensions note checked; (II) the Euclidean-to-Lorentzian step for the zeta function.

Part I checks `extensions_gemini_carbon.txt` (attached by Jay, 12 November) claim by claim. Its own labels are kept.
Part II is Jay's suggestion: the step missing from the Riemann layer is the reconstruction's quarter turn applied
to the spectral zeta function.

Claims registered before the first run (12 November, evening).

I-A. Gemini Prop 1.1: rho_L W_0(l) = F(l) = E(l)/2 at the throat; sigma W_0/F = (Lambda a)^2; rho_L/sigma = (Lambda l)^-2.
I-B. Gemini Prop 2.2: with Y = 2 T3R + (B-L) on (S_L + S_R) x (C^3 + det^-1) the sixteen states are one generation
     with a right-handed neutrino (Q = T3 + Y/2); all gauge anomaly sums vanish; and exactly six central elements of
     SU(3) x SU(2) x U(1) act trivially on the fermions and the Higgs.
I-C. tr(B-L) = 0 on three leaf slots and one advance slot is the same equation as x15 D's N_c y_Q + y_L = 0.
I-D. Both of Gemini's routes to U(3) contain the leaf's rotations: so(6) cap sp(6,R) is 9-dimensional and contains
     the simultaneous rotation of x and p; and so(3) sits in u(3) acting on the complexified tangent space.
     So in either route a spatial rotation turns the triplet index. (Gemini's own scope note says the bundle has to
     be unsoldered; this gate says why.)
I-E. Gemini Prop 4.1: for a positive second-order operator along the advance with several bound states, the
     reflected kernel G(-s, s') on s, s' > 0 has rank one.
I-F. Triality on T + T* (Gemini 4.2), tested harder than the note does.
  F1. Under Spin(4) x Spin(4) in Spin(8) the three eights are (2,2;1,1)+(1,1;2,2), (2,1;2,1)+(1,2;1,2) and
      (2,1;1,2)+(1,2;2,1): a vector of each factor; like-chirality bispinors; unlike-chirality bispinors.
      They are three different things, not three copies of one.
  F2. The three characters agree on the two-parameter torus theta_4 = 0, theta_1 + theta_2 + theta_3 = 0 (G_2's)
      and disagree at a generic point of the three-parameter torus theta_4 = 0 and of the full torus.
      So a group acting alike on all three has rank at most 2; the Standard Model group has rank 4.
  F3. B-L = diag(1/3, 1/3, 1/3, -1) on the vector eight has charges {0, 0, +-2/3 (x3)} on one spinor eight and
      {+-1, +-1/3 (x3)} on the other: it does not act alike on the three.

II. THE TURN. [M] identities, each standard; the reading is in NOTES 14.3.
 II-1. The leaf's levels are the Matsubara frequencies of the full turn (beta = 2 pi), and Riemann's functional
       equation is the statement that the sum over levels equals a Planck integral at that temperature:
           zeta(s) = 2 sin(pi s/2) int_0^oo w^(-s)/(e^(2 pi w) - 1) dw,   Re s < 0.
 II-2. With the leaf's degeneracy: sum n^2 n^(-s) = zeta(s-2) = -2 sin(pi s/2) int_0^oo w^(2-s)/(e^(2 pi w) - 1) dw,
       Re s < 2: the leaf's spectral zeta function is a moment of black-body radiation at the ladder's temperature.
 II-3. Hermite's formula: zeta(s) = 1/(s-1) + 1/2 + 2 int_0^oo sin(s arctan t)/((1+t^2)^(s/2)(e^(2 pi t) - 1)) dt,
       i.e. continuum + half a level at the wall + a Planck-weighted integral along the turned spectral axis.
       It vanishes at the first zero.
 II-4. The leaf's response (x12): sum 2k^2/(k^2 + n^2) = (pi k - 1) + 2 pi k/(e^(2 pi k) - 1).
 II-5. The zeta function is the Mellin transform over the angle of the turn:
       int_0^oo th^(w-1) Tr e^(-th B) d th = Gamma(w) zeta(w-2), with Tr e^(-th B) = sum n^2 e^(-th n).
 II-6. Weil's form is of Wightman type and Lagarias's is of Schwinger type with the same measure: with the first
       40 zeros, sum_g 1/(k^2 + g^2) is the Laplace transform of sum_g e^(-g tau)/g... checked as
       int_0^oo e^(-k tau) [sum_g sin(g tau)/g] d tau = sum_g 1/(k^2 + g^2), and a zero moved off the line makes the
       Wightman matrix [w(u_i - u_j)] indefinite.
"""
import itertools
import math

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 25
ok = True
R = sp.Rational


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# ================================================================== I-A
G, Lam, l, a = sp.symbols('G Lambda l a', positive=True)
W0 = lambda x: 2*sp.pi**2*x**3
E = lambda x: 3*sp.pi*x/(2*G)
F = lambda x: E(x)/2
rhoL = 3/(8*sp.pi*G*l**2)
sub = {G: 6*sp.pi/Lam**2}
sigma = Lam**4/(16*sp.pi**2)
gate("I-A rho_L W_0(l) = F(l); sigma W_0/F = (Lambda a)^2; rho_L/sigma = (Lambda l)^-2",
     sp.simplify(rhoL*W0(l) - F(l)) == 0
     and sp.simplify((sigma*W0(a)/F(a)).subs(sub) - (Lam*a)**2) == 0
     and sp.simplify((rhoL/sigma).subs(sub) - 1/(Lam*l)**2) == 0)

# ================================================================== I-B
states = []          # (name, colour dim, T3L, Y) with Y = 2 T3R + (B-L); chirality +1 for S_L, -1 for S_R
# (first run: B-L = -1 was a Python int, so t3 + y/2 became a Float and the comparison failed; typing slip)
for colour, BL, cname in ((3, R(1, 3), "q"), (1, R(-1), "l")):
    for t3 in (R(1, 2), -R(1, 2)):
        states.append((cname + "_L", colour, t3, 0 + BL, +1))          # S_L: doublet of SU(2)_L, T3R = 0
    for t3r in (R(1, 2), -R(1, 2)):
        states.append((cname + "_R", colour, 0, 2*t3r + BL, -1))       # S_R: singlet of SU(2)_L
charges = sorted((nm, c, t3 + y/2) for nm, c, t3, y, _ in states)
want = sorted([("q_L", 3, R(2, 3)), ("q_L", 3, -R(1, 3)), ("q_R", 3, R(2, 3)), ("q_R", 3, -R(1, 3)),
               ("l_L", 1, 0), ("l_L", 1, -1), ("l_R", 1, 0), ("l_R", 1, -1)])
ys = sorted((nm, y) for nm, c, t3, y, _ in states)
gate("I-B sixteen states = one generation with nu_R: Y = (1/3; 4/3, -2/3 | -1; 0, -2), charges (2/3, -1/3 | 0, -1)",
     charges == want and sum(c for _, c, _, _, _ in states) == 16
     and ys == sorted([("q_L", R(1, 3))]*2 + [("q_R", R(4, 3)), ("q_R", -R(2, 3))] + [("l_L", -1)]*2 + [("l_R", 0), ("l_R", -2)]))
an_Y = sum(ch*c*y for _, c, _, y, ch in states)
an_Y3 = sum(ch*c*y**3 for _, c, _, y, ch in states)
an_22 = sum(c*y for nm, c, t3, y, ch in states if ch == 1)/2          # per doublet
an_33 = sum(ch*y for nm, c, t3, y, ch in states if c == 3)
gate("I-B anomaly sums vanish: grav-U(1), U(1)^3, SU(2)^2 U(1), SU(3)^2 U(1)", (an_Y, an_Y3, an_22, an_33) == (0, 0, 0, 0))
kernel = []
for k3 in range(3):
    for eps in (1, -1):
        for m in range(12):                      # phi = m pi/6; U(1) acts as exp(3 i Y phi)
            phi = sp.pi*m/6
            w3 = sp.exp(2*sp.pi*sp.I*k3/3)
            acts = []
            for nm, c, t3, y, ch in states:
                acts.append((w3 if c == 3 else 1)*(eps if nm.endswith("_L") else 1)*sp.exp(3*sp.I*y*phi))
            acts.append(eps*sp.exp(3*sp.I*phi))  # the Higgs doublet, Y = 1
            if all(sp.simplify(x - 1) == 0 for x in acts):
                kernel.append((k3, eps, m))
gate(f"I-B exactly six central elements act trivially (found {len(kernel)}): the group is the product mod Z_6",
     len(kernel) == 6)

# ================================================================== I-C
Nc, yQ, yL = sp.symbols('N_c y_Q y_L')
BLq, BLl = sp.symbols('BL_q BL_l')
gate("I-C tr(B-L) on N_c leaf slots + 1 advance slot = 2 (N_c y_Q + y_L), with y = (B-L)/2 for the doublets",
     sp.expand((Nc*BLq + BLl) - 2*(Nc*yQ + yL).subs({yQ: BLq/2, yL: BLl/2})) == 0
     and 3*R(1, 3) + (-1) == 0)

# ================================================================== I-D
def antisym_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n))
            m[i, j], m[j, i] = 1, -1
            out.append(m)
    return out


Om = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
b6 = antisym_basis(6)
dim_u3 = len(b6) - np.linalg.matrix_rank(np.array([(b.T@Om + Om@b).ravel() for b in b6]))
rot = [np.block([[m, np.zeros((3, 3))], [np.zeros((3, 3)), m]]) for m in antisym_basis(3)]
rot_in = all(np.allclose(r.T@Om + Om@r, 0) for r in rot)
gate("I-D so(6) cap sp(6,R) has dimension 9 and contains the rotation of x and p together", dim_u3 == 9 and rot_in)
gate("I-D so(3) is inside u(3) on the complexified tangent space (real antisymmetric = anti-Hermitian)",
     all(np.allclose(m.conj().T, -m) for m in antisym_basis(3)))

# ================================================================== I-E
Ngrid, Lbox = 1201, 12.0
x = np.linspace(-Lbox, Lbox, Ngrid)
h = x[1] - x[0]
U = 9.0 - 6.0/np.cosh(x)**2                    # level n = 3 with a well holding two bound states (at 5 and 8)
Lop = (np.diag(2.0/h**2 + U) - np.diag(np.ones(Ngrid - 1)/h**2, 1) - np.diag(np.ones(Ngrid - 1)/h**2, -1))
evals = np.linalg.eigvalsh(Lop)
Gm = np.linalg.inv(Lop)
mid = Ngrid//2
pos = np.arange(mid + 20, mid + 420, 8)
neg = 2*mid - pos                               # the reflected points
sv = np.linalg.svd(Gm[np.ix_(neg, pos)], compute_uv=False)
print(f"      lowest eigenvalues of the operator: {evals[0]:.3f}, {evals[1]:.3f}, {evals[2]:.3f}; "
      f"reflected kernel singular values: {sv[0]:.3e}, {sv[1]:.1e}")
gate("I-E positive operator with two bound states; reflected kernel has rank one", evals[0] > 0 and evals[1] < 8.9 and sv[1]/sv[0] < 1e-9)

# ================================================================== I-F
e = np.eye(4)
w_v = [s*e[i] for i in range(4) for s in (1, -1)]
w_s = [np.array(c)/2 for c in itertools.product((1, -1), repeat=4) if c.count(-1) % 2 == 0]
w_c = [np.array(c)/2 for c in itertools.product((1, -1), repeat=4) if c.count(-1) % 2 == 1]


def su2_4(w):          # (T_AL, T_AR, T_BL, T_BR): Spin(4)_A on axes 1,2 and Spin(4)_B on axes 3,4
    return ((w[0] + w[1])/2, (w[0] - w[1])/2, (w[2] + w[3])/2, (w[2] - w[3])/2)


def content(ws):
    return sorted(tuple(float(v) for v in su2_4(w)) for w in ws)


def rep(dims):         # weights of a product of SU(2) representations of the given dimensions
    return sorted(itertools.product(*[[(d - 1)/2 - k for k in range(d)] for d in dims]))


gate("I-F1 8_v = (2,2;1,1)+(1,1;2,2), 8_s = (2,1;2,1)+(1,2;1,2), 8_c = (2,1;1,2)+(1,2;2,1)",
     content(w_v) == sorted(rep((2, 2, 1, 1)) + rep((1, 1, 2, 2)))
     and content(w_s) == sorted(rep((2, 1, 2, 1)) + rep((1, 2, 1, 2)))
     and content(w_c) == sorted(rep((2, 1, 1, 2)) + rep((1, 2, 2, 1))))


def chi(ws, th):
    return float(sum(np.cos(np.dot(w, th)) for w in ws))


rng = np.random.default_rng(7)
eq_g2 = all(abs(chi(w_v, t) - chi(w_s, t)) < 1e-12 and abs(chi(w_v, t) - chi(w_c, t)) < 1e-12
            for t in (np.array([p, q, -p - q, 0.0]) for p, q in rng.uniform(0, 6, (20, 2))))
t3 = np.array([0.7, 1.9, 2.3, 0.0])
t4 = np.array([0.7, 1.9, 2.3, 1.1])
gate("I-F2 the three characters agree on G_2's torus and differ on generic rank-3 and rank-4 tori",
     eq_g2 and abs(chi(w_v, t3) - chi(w_s, t3)) > 0.1 and abs(chi(w_s, t4) - chi(w_c, t4)) > 0.1)
BLvec = np.array([1/3, 1/3, 1/3, -1.0])
bl = lambda ws: sorted(round(float(np.dot(w, BLvec)), 6) for w in ws)
print("      B-L on the three eights:", bl(w_v), bl(w_s), bl(w_c))
gate("I-F3 B-L is {+-1/3 x3, +-1} on the vector, {0, 0, +-2/3 x3} on one spinor, {+-1, +-1/3 x3} on the other",
     bl(w_s) == sorted([0.0, 0.0] + [round(2/3, 6)]*3 + [round(-2/3, 6)]*3)
     and bl(w_c) == sorted([1.0, -1.0] + [round(1/3, 6)]*3 + [round(-1/3, 6)]*3) and bl(w_v) == bl(w_c))

# ================================================================== II
planck = lambda w: 1/mp.expm1(2*mp.pi*w)
# (first run: II-1 and II-2 failed on quadrature, not on the identity: w^(-s-1) at w -> 0 oscillates in ln w
#  for complex s and mp.quad on [0, 1] missed the 1e-15 tolerance. Now integrated in x = ln w on a fixed mesh,
#  tolerance 1e-12. Claims unchanged.)
XM = [mp.mpf(v) for v in range(-120, 5, 2)]
logquad = lambda f: mp.quad(lambda x: f(mp.exp(x))*mp.exp(x), XM)
okII1 = True
for s in (mp.mpf('-1.5'), mp.mpc('-0.5', '3')):
    rhs = 2*mp.sin(mp.pi*s/2)*logquad(lambda w: w**(-s)*planck(w))
    okII1 &= abs(rhs - mp.zeta(s)) < mp.mpf(10)**-12
gate("II-1 zeta(s) = 2 sin(pi s/2) x Planck integral at beta = 2 pi (s = -1.5 and -0.5 + 3i)", okII1)
okII2 = True
for s in (mp.mpf('1.5'), mp.mpc('0.5', '2')):
    rhs = -2*mp.sin(mp.pi*s/2)*logquad(lambda w: w**(2 - s)*planck(w))
    okII2 &= abs(rhs - mp.zeta(s - 2)) < mp.mpf(10)**-12
gate("II-2 the leaf's spectral zeta zeta(s-2) = -2 sin(pi s/2) x black-body moment (s = 1.5 and 0.5 + 2i)", okII2)


def hermite(s):
    f = lambda t: mp.sin(s*mp.atan(t))/((1 + t*t)**(s/2))*planck(t)
    return 1/(s - 1) + mp.mpf(1)/2 + 2*mp.quad(f, [0, 0.5, 1, 2, 4, 8, mp.inf])


rho1 = mp.mpf('0.5') + 1j*mp.zetazero(1).imag
print(f"      Hermite at the first zero: |pole + 1/2 + thermal| = {mp.nstr(abs(hermite(rho1)), 3)}; "
      f"pole + 1/2 = {mp.nstr(1/(rho1 - 1) + 0.5, 6)}")
gate("II-3 Hermite's formula reproduces zeta at s = 2 and 0.3 + 5i and vanishes at the first zero",
     abs(hermite(mp.mpf(2)) - mp.zeta(2)) < mp.mpf(10)**-15
     and abs(hermite(mp.mpc('0.3', '5')) - mp.zeta(mp.mpc('0.3', '5'))) < mp.mpf(10)**-12
     and abs(hermite(rho1)) < mp.mpf(10)**-12)
k = mp.mpf('1.7')
gate("II-4 sum 2k^2/(k^2+n^2) = (pi k - 1) + 2 pi k/(e^(2 pi k) - 1)",
     abs(mp.nsum(lambda n: 2*k*k/(k*k + n*n), [1, mp.inf]) - ((mp.pi*k - 1) + 2*mp.pi*k*planck(k))) < mp.mpf(10)**-15)
w = mp.mpf('4.5')
trace = lambda th: mp.exp(-th)*(1 + mp.exp(-th))/(1 - mp.exp(-th))**3
gate("II-5 Mellin transform over the angle of the turn of Tr e^(-theta B) is Gamma(w) zeta(w-2)",
     abs(mp.quad(lambda th: th**(w - 1)*trace(th), [0, 1, 10, mp.inf]) - mp.gamma(w)*mp.zeta(w - 2)) < mp.mpf(10)**-12)
gam = [float(mp.zetazero(j).imag) for j in range(1, 41)]
kk = 2.0
# (first run: mp.quad on [0, inf] lost accuracy on the oscillation; fixed mesh to tau = 20. Claim unchanged.)
lap = sum(float(mp.quad(lambda tau: mp.exp(-kk*tau)*mp.sin(g*tau)/g, mp.linspace(0, 20, 201))) for g in gam[:5])
gate("II-6 Schwinger and Wightman forms carry the same measure (first five zeros)",
     abs(lap - sum(1/(kk*kk + g*g) for g in gam[:5])) < 1e-10)
u = np.linspace(0, 3.0, 25)
Wm = np.array([[sum(np.cos(g*(ui - uj)) for g in gam) for uj in u] for ui in u])
delta = 0.2                                   # move the first zero off the line: rho = 1/2 +- delta +- i gamma
Wbad = Wm - np.array([[np.cos(gam[0]*(ui - uj)) for uj in u] for ui in u]) \
    + np.array([[np.cosh(delta*(ui - uj))*np.cos(gam[0]*(ui - uj)) for uj in u] for ui in u])
print(f"      Wightman matrix, zeros on the line: min eigenvalue {np.linalg.eigvalsh(Wm)[0]:+.2e}; "
      f"first zero moved off by 0.2: {np.linalg.eigvalsh(Wbad)[0]:+.2e}")
gate("II-6 on the line the Wightman matrix is non-negative; one zero off the line makes it indefinite",
     np.linalg.eigvalsh(Wm)[0] > -1e-9 and np.linalg.eigvalsh(Wbad)[0] < -1e-6)

# ---- II-6, second gate, RE-POSED after the first run.
# The first run's gate stays above and stays failing: on u in [0, 3] with forty zeros, moving one zero off the line
# by 0.2 does NOT make the matrix indefinite (min eigenvalue +20.7 both ways). The claim as registered was wrong
# for that window. What is true, and registered now before this second run: the off-line term is
# cosh(delta u) cos(gamma u), which grows, so the matrix turns indefinite once the window is long enough that
# cosh(delta L) outweighs the other zeros; with delta = 0.2 and forty zeros, L = 50 is enough and L = 3 is not.
u2 = np.linspace(0, 50.0, 60)
D = u2[:, None] - u2[None, :]
Wm2 = sum(np.cos(g*D) for g in gam)
Wbad2 = Wm2 - np.cos(gam[0]*D) + np.cosh(delta*D)*np.cos(gam[0]*D)
print(f"      window 50: on the line min eigenvalue {np.linalg.eigvalsh(Wm2)[0]:+.2e}; first zero off by 0.2: {np.linalg.eigvalsh(Wbad2)[0]:+.2e}")
gate("II-6b (re-posed) an off-line zero is seen only by a window longer than about (1/delta) ln(number of zeros): L = 50 sees it",
     np.linalg.eigvalsh(Wm2)[0] > -1e-6 and np.linalg.eigvalsh(Wbad2)[0] < -1.0)

print("\nALL PASS" if ok else "\nSOME FAIL (II-6's first-posed gate is left failing on purpose; see II-6b)")
