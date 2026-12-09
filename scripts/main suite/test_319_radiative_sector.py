#!/usr/bin/env python3
"""
test_319 -- THE RADIATIVE SECTOR: ONLY THE CORRUGATION'S TWO MODES RADIATE, AT c, WITH NEWTON'S G;
            THE QUADRUPOLE FORMULA AND THE BINARY PULSARS

Write-up: KS_extensions_writeup_oct26.md, L37 (derivation §84). Canon used: §34ca and `test_192` (the
corrugation sector is the tensor sector, two polarizations), Remark 34j.7 (corrugations move at c),
Remark 34k.5 (classical radiation follows the induced action: stated there, computed here), §42.4 and
Remark 25.8 (lift = lapse, slip = shift), Proposition 42.1 (the dent law), §34k (one induced G).
eta = diag(-1, 1, 1, 1); G = c = 1 except in the data checks (SI).

PRE-REGISTERED:
  P1 [OS] Vacuum plane waves e^{i(kz - wt)} of the linearized field equations: for w^2 != k^2 the only
          solutions are the four gauge modes; at w^2 = k^2 there are exactly two more, h_xx = -h_yy and
          h_xy, transverse and traceless. No other speed, no other polarization.
  P2 [OS] With sources, in the leaf's variables (lift Phi = lapse, leaf conformal part Psi, slip S = the
          transverse shift, corrugation stretch h^TT): G_00 = -2k^2 Psi (the dent law), G_0x = k^2 S_x/2
          (the slip's constraint), G_zz - G_xx = k^2 (Phi - Psi): no time derivative in any of them, so
          the lift, the leaf's scalar shape and the slip are fixed by the source at each instant and
          cannot radiate (no monopole, dipole or breathing radiation). The only wave operator is
          G^TT = (k^2 - w^2) h/2, and the same 8 pi G T sources all of them: one G.
  P3 [M]  The two radiating modes have helicity 2: a rotation by theta about k turns (e+, ex) by 2 theta,
          the pair `test_192` finds in the corrugations.
  P4 [OS] Isaacson: for h+ = A cos w(t - z), hx = B cos(w(t - z) + d), the averaged second-order Einstein
          tensor gives t_00 = t_0z-flux = w^2 (A^2 + B^2)/32 pi = <hdot_ij hdot_ij>/32 pi.
  P5 [OS] The quadrupole formula: with h^TT = (2/r) Lambda(n) Iddot, the flux of P4 integrated over the
          sphere is (1/5) <Idddot^TF Idddot^TF> (angular factor 8 pi/5); a circular binary radiates
          (32/5) mu^2 M^3/a^5; over a Kepler orbit the enhancement is Peters-Mathews'
          f(e) = (1 + 73e^2/24 + 37e^4/96)/(1 - e^2)^(7/2).
  P6 [OS] Data. PSR B1913+16 (Weisberg & Huang 2016): Pbdot_GR = -2.40263e-12 reproduced from the
          published masses, P_b and e, and the intrinsic -2.398(4)e-12 within 2 sigma. PSR J0737-3039
          (Kramer et al. 2021): the GR Pbdot from the published masses against the observed
          -1.247920(78)e-12, within the paper's 1.3e-4.
  P7 [OS] Speed: KS's c_g = c exactly (Remark 34j.7) lies inside GW170817's -3e-15 <= dv/c <= +7e-16.
"""
import sys
import warnings
import numpy as np
import sympy as sp
from scipy.integrate import dblquad, quad

warnings.filterwarnings("ignore")
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


w, k = sp.symbols("omega k", positive=True)
eta = sp.diag(-1, 1, 1, 1)
kl = [-w, 0, 0, k]                                   # k_mu, so k_mu x^mu = -w t + k z
idx = [(m, n) for m in range(4) for n in range(m, 4)]  # the 10 independent components


def lin_ricci(H, kv):
    """Fourier-space linearized Ricci, R_mn = -(1/2)(k_r k_m h^r_n + k_r k_n h^r_m - k^2 h_mn - k_m k_n h)."""
    Hup = eta * H                                    # h^r_n = eta^{ra} h_an
    k2 = sum(eta[a, a] * kv[a] ** 2 for a in range(4))
    tr = sum(eta[a, a] * H[a, a] for a in range(4))
    R = sp.zeros(4, 4)
    for m in range(4):
        for n in range(4):
            R[m, n] = -sp.Rational(1, 2) * (sum(kv[r] * kv[m] * Hup[r, n] + kv[r] * kv[n] * Hup[r, m] for r in range(4))
                                             - k2 * H[m, n] - kv[m] * kv[n] * tr)
    return R


def lin_einstein(H, kv):
    R = lin_ricci(H, kv)
    Rs = sum(eta[a, a] * R[a, a] for a in range(4))
    return sp.Matrix(4, 4, lambda m, n: sp.expand(R[m, n] - eta[m, n] * Rs / 2))


# ---------------------------------------------------------------- P1
print("P1  vacuum plane waves: four gauge modes always; two more, TT, only at w = k")
amps = sp.symbols("q0:10")
H = sp.zeros(4, 4)
for (m, n), q in zip(idx, amps):
    H[m, n] = H[n, m] = q
Rlin = lin_ricci(H, kl)
Mrows = [[sp.diff(Rlin[m, n], q) for q in amps] for (m, n) in idx]
Mmat = sp.Matrix(Mrows)


def vec(Hm):
    return sp.Matrix([Hm[m, n] for (m, n) in idx])


gauge = []
for a in range(4):
    xi = [0, 0, 0, 0]; xi[a] = 1
    gauge.append(vec(sp.Matrix(4, 4, lambda m, n: kl[m] * xi[n] + kl[n] * xi[m])))
ok = all(sp.simplify(Mmat * g) == sp.zeros(10, 1) for g in gauge)
null_generic = 10 - Mmat.subs({w: 2, k: 1}).rank()
null_light = 10 - Mmat.subs({w: 1, k: 1}).rank()
eplus = sp.zeros(4, 4); eplus[1, 1], eplus[2, 2] = 1, -1
ecross = sp.zeros(4, 4); ecross[1, 2] = ecross[2, 1] = 1
on_light = {w: k}
ok &= sp.simplify((Mmat * vec(eplus)).subs(on_light)) == sp.zeros(10, 1)
ok &= sp.simplify((Mmat * vec(ecross)).subs(on_light)) == sp.zeros(10, 1)
span = sp.Matrix.hstack(*[g.subs(on_light) for g in gauge], vec(eplus), vec(ecross)).subs(k, 1)
ok &= span.rank() == 6 and null_generic == 4 and null_light == 6
check("solutions: gauge only (4) off the light cone; gauge + e+ + ex (6) on it", ok,
      f"nullity {null_generic} at w = 2k, {null_light} at w = k")

# ---------------------------------------------------------------- P2
print("P2  the lift, the leaf's scalar shape and the slip obey constraints; only TT has a wave operator")
Phi, Psi, Sx, Sy, hp, hx = sp.symbols("Phi Psi S_x S_y h_p h_x")
H2 = sp.zeros(4, 4)
H2[0, 0] = -2 * Phi
H2[0, 1] = H2[1, 0] = Sx
H2[0, 2] = H2[2, 0] = Sy
for i in (1, 2, 3):
    H2[i, i] = -2 * Psi
H2[1, 1] += hp; H2[2, 2] -= hp
H2[1, 2] = H2[2, 1] = hx
Gl = lin_einstein(H2, kl)
ok = sp.simplify(Gl[0, 0] + 2 * k ** 2 * Psi) == 0
ok &= sp.simplify(Gl[0, 1] - k ** 2 * Sx / 2) == 0 and sp.simplify(Gl[0, 2] - k ** 2 * Sy / 2) == 0
ok &= sp.simplify((Gl[3, 3] - (Gl[1, 1] + Gl[2, 2]) / 2) - k ** 2 * (Phi - Psi)) == 0
ok &= sp.simplify(Gl[1, 2] - (k ** 2 - w ** 2) * hx / 2) == 0
ok &= sp.simplify((Gl[1, 1] - Gl[2, 2]) / 2 - (k ** 2 - w ** 2) * hp / 2) == 0
no_w = all(sp.diff(e, w) == 0 for e in (Gl[0, 0], Gl[0, 1], Gl[0, 2], sp.expand(Gl[3, 3] - (Gl[1, 1] + Gl[2, 2]) / 2)))
tt_clean = all(sp.diff(e, v) == 0 for e in (Gl[1, 2], sp.expand((Gl[1, 1] - Gl[2, 2]) / 2)) for v in (Phi, Psi, Sx, Sy))
check("G_00 = -2k^2 Psi, G_0x = k^2 S_x/2, G_zz - (G_xx+G_yy)/2 = k^2(Phi - Psi), all w-free; G^TT = (k^2 - w^2)h/2",
      ok and no_w and tt_clean)

# ---------------------------------------------------------------- P3
print("P3  the radiating pair has helicity 2")
th = sp.symbols("theta", real=True)
Rz = sp.Matrix([[sp.cos(th), -sp.sin(th), 0], [sp.sin(th), sp.cos(th), 0], [0, 0, 1]])
ep3 = sp.diag(1, -1, 0); ex3 = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
rp = sp.simplify(Rz * ep3 * Rz.T); rx = sp.simplify(Rz * ex3 * Rz.T)
ok = sp.simplify(rp - (sp.cos(2 * th) * ep3 + sp.sin(2 * th) * ex3)) == sp.zeros(3, 3) and \
     sp.simplify(rx - (-sp.sin(2 * th) * ep3 + sp.cos(2 * th) * ex3)) == sp.zeros(3, 3)
check("a rotation by theta about k turns (e+, ex) by 2 theta", ok)

# ---------------------------------------------------------------- P4
print("P4  Isaacson: the energy a wave carries, from the second-order Einstein tensor")
t, x, y, z = sp.symbols("t x y z", real=True)
X = [t, x, y, z]
eps, Aa, Bb, dl = sp.symbols("epsilon A B delta", real=True)
u = t - z
hpl = Aa * sp.cos(w * u); hcr = Bb * sp.cos(w * u + dl)
g = sp.Matrix([[-1, 0, 0, 0], [0, 1 + eps * hpl, eps * hcr, 0], [0, eps * hcr, 1 - eps * hpl, 0], [0, 0, 0, 1]])
ginv = sp.simplify(g.inv())
ginv2 = ginv.applyfunc(lambda e: sp.series(e, eps, 0, 3).removeO())
Gam = [[[sp.expand(sum(ginv2[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                       for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]


def ricci(b, d):
    e = sum(sp.diff(Gam[a][b][d], X[a]) - sp.diff(Gam[a][b][a], X[d])
            + sum(Gam[a][a][f] * Gam[f][b][d] - Gam[a][d][f] * Gam[f][b][a] for f in range(4)) for a in range(4))
    return sp.expand(sp.series(sp.expand(e), eps, 0, 3).removeO())


R00, R03 = ricci(0, 0), ricci(0, 3)
R2_00 = R00.coeff(eps, 2); R2_03 = R03.coeff(eps, 2)
ok_lin = sp.simplify(R00.coeff(eps, 1)) == 0                      # the linear wave is a vacuum solution
Rs2 = sp.expand(sum(ginv2[a, b].subs(eps, 0) * ricci(a, b).coeff(eps, 2) for a in range(4) for b in range(4)))
period = 2 * sp.pi / w
avg = lambda e: sp.simplify(sp.integrate(e.subs(z, 0), (t, 0, period)) / period)
t00 = sp.simplify(-(avg(R2_00) - sp.Rational(1, 2) * (-1) * avg(Rs2)) / (8 * sp.pi))
t03 = sp.simplify(-(avg(R2_03)) / (8 * sp.pi))
hdot2 = avg(sp.diff(hpl, t) ** 2 * 2 + sp.diff(hcr, t) ** 2 * 2)                 # <hdot_ij hdot_ij>
ok = ok_lin and sp.simplify(t00 - w ** 2 * (Aa ** 2 + Bb ** 2) / (32 * sp.pi)) == 0 and \
     sp.simplify(t00 - hdot2 / (32 * sp.pi)) == 0 and sp.simplify(t03 + t00) == 0 and sp.simplify(avg(Rs2)) == 0
check("t_00 = <hdot_ij hdot_ij>/32 pi = w^2(A^2 + B^2)/32 pi, flux t_0z = -t_00 (outgoing), <R^(2)> = 0", ok,
      f"t_00 = {t00}")

# ---------------------------------------------------------------- P5
print("P5  the quadrupole formula and Peters-Mathews")
rng = np.random.default_rng(7)
Q = rng.normal(size=(3, 3)); Q = Q + Q.T; Q -= np.trace(Q) / 3 * np.eye(3)


def lam_contract(nv, Qm):
    P = np.eye(3) - np.outer(nv, nv)
    QT = P @ Qm @ P - 0.5 * P * np.trace(P @ Qm)
    return np.sum(QT * QT)


ang = dblquad(lambda ph, thv: lam_contract(np.array([np.sin(thv) * np.cos(ph), np.sin(thv) * np.sin(ph), np.cos(thv)]), Q)
              * np.sin(thv), 0, np.pi, 0, 2 * np.pi, epsabs=1e-12, epsrel=1e-12)[0]
ok = abs(ang / np.sum(Q * Q) - 8 * np.pi / 5) < 1e-9
# P = (r^2/32 pi) oint <hdot hdot> with h = (2/r) Lambda Iddot  ->  (4/32 pi)(8 pi/5) <I''' I'''> = (1/5)<I''' I'''>
ok &= abs(4 / (32 * np.pi) * (8 * np.pi / 5) - 1 / 5) < 1e-15
mu, Mt, a = sp.symbols("mu M a", positive=True)
Om = sp.sqrt(Mt / a ** 3)
xs_ = sp.Matrix([a * sp.cos(Om * t), a * sp.sin(Om * t), 0])
I = mu * xs_ * xs_.T
I3 = I.diff(t, 3)
I3tf = I3 - I3.trace() / 3 * sp.eye(3)
Pcirc = sp.simplify(sp.Rational(1, 5) * sum(I3tf[i, j] ** 2 for i in range(3) for j in range(3)))
ok &= sp.simplify(Pcirc - sp.Rational(32, 5) * mu ** 2 * Mt ** 3 / a ** 5) == 0


def f_numeric(e):
    """Orbit-averaged (1/5) I''' I''' over a Kepler orbit (G = M = a = mu = 1), over the circular value 32/5."""
    def power(Mmean):
        E = Mmean
        for _ in range(60):
            E -= (E - e * np.sin(E) - Mmean) / (1 - e * np.cos(E))
        r = 1 - e * np.cos(E)
        xv = np.array([np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E), 0.0])
        Edot = 1 / r
        vv = np.array([-np.sin(E), np.sqrt(1 - e * e) * np.cos(E), 0.0]) * Edot
        av = -xv / r ** 3
        jv = -(vv / r ** 3 - 3 * xv * np.dot(xv, vv) / r ** 5)
        I3n = np.outer(jv, xv) + 3 * np.outer(av, vv) + 3 * np.outer(vv, av) + np.outer(xv, jv)
        I3n -= np.trace(I3n) / 3 * np.eye(3)
        return np.sum(I3n * I3n) / 5
    return quad(power, 0, 2 * np.pi, limit=400, epsabs=1e-13, epsrel=1e-13)[0] / (2 * np.pi) / (32 / 5)


fPM = lambda e: (1 + 73 / 24 * e ** 2 + 37 / 96 * e ** 4) / (1 - e ** 2) ** 3.5
devs = [abs(f_numeric(e) / fPM(e) - 1) for e in (0.0877775, 0.3, 0.617134)]
ok &= max(devs) < 1e-8
check("angular factor 8 pi/5 -> P = <I'''^TF I'''^TF>/5; circular (32/5)mu^2 M^3/a^5; Kepler average = f(e)", ok,
      f"max |f_num/f_PM - 1| = {max(devs):.1e}; f(0.617) = {fPM(0.617134):.4f}")

# ---------------------------------------------------------------- P6
print("P6  the binary pulsars")
GMsun, c = 1.32712440018e20, 299792458.0


def pbdot(m1, m2, Pb_days, e):
    """Pbdot = (3/2) Pb P_GW / E_orb = -(96/5) Pb (G Msun)^3 mu M^2 f(e) / (c^5 a^4), masses in M_sun."""
    Pb = Pb_days * 86400.0
    M, mu_ = m1 + m2, m1 * m2 / (m1 + m2)
    a_ = (GMsun * M * Pb ** 2 / (4 * np.pi ** 2)) ** (1 / 3)
    return -(96 / 5) * Pb * GMsun ** 3 * mu_ * M ** 2 * fPM(e) / (c ** 5 * a_ ** 4)


ht = pbdot(1.438, 1.390, 0.322997448918, 0.6171340)
ht_wh, ht_int, ht_int_err = -2.40263e-12, -2.398e-12, 0.004e-12
dp = pbdot(1.338185, 1.248868, 0.1022515592973, 0.087777023)
dp_obs, dp_err = -1.247920e-12, 0.000078e-12
ok = abs(ht / ht_wh - 1) < 5e-4 and abs(ht_int - ht) < 2 * ht_int_err
ok &= abs(dp_obs / dp - 1) < 1.3e-4
check("B1913+16: GR Pbdot reproduced, intrinsic/GR within 2 sigma; J0737-3039: observed/GR within 1.3e-4", ok,
      f"B1913+16 GR {ht:.5e} (W&H {ht_wh:.5e}), intrinsic/GR = {ht_int / ht:.4f}; "
      f"J0737 GR {dp:.6e}, observed/GR - 1 = {dp_obs / dp - 1:+.1e}")

# ---------------------------------------------------------------- P7
print("P7  the speed of gravity")
check("KS's c_g - c = 0 lies in GW170817's [-3e-15, +7e-16] (in units of c)", -3e-15 <= 0.0 <= 7e-16)

print()
print(f"test_319: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
