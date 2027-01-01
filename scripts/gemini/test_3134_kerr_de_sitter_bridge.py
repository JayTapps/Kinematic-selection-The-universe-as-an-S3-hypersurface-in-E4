#!/usr/bin/env python3
"""test_3134 (Gemini's test_3118_kerr_de_sitter_bridge.py of 26 December, commit dbd0eaf2 on gemini/pick1-kerr-ds-26dec26,
renumbered because 3118 was taken; run blind by Claude under python3 -I, 8/8, 1 January 2027). Canon: Remark 32.12, row 80.

Pick 1 (board): Kerr-Newman-de Sitter Boyer-Lindquist spatial slice against
(A) the rescaled oblate-Flamm base in E^4, and (B) the pure de Sitter S^3 base
lifted radially into E^5.

Parameters: ell = Lambda/3 > 0, Xi = 1 + ell*a^2, Delta_theta = 1 + ell*a^2*cos^2(theta),
Sigma = r^2 + a^2*cos^2(theta), Delta_r = (r^2 + a^2)*(1 - ell*r^2) - 2*M*r + q^2,
Delta_r0 = (r^2 + a^2)*(1 - ell*r^2).

Pre-registered claims (verified under python3 -I with exact SymPy + numerical sweep):
  K1  Speed identities on every horizon (Delta_r = 0: r_-, r_+, and cosmological r_c):
      V^2 = 1 - Delta_r/(r^2+a^2) = ell*r^2 + V_M^2,
      V_eff^2 = 1 - Delta_r/(Xi*(r^2+a^2)) = (V^2 + ell*a^2)/Xi,
      V_dS^2 = 1 - Delta_r/Delta_r0 = (2*M*r - q^2)/((r^2+a^2)*(1 - ell*r^2));
      all three equal 1 identically when Delta_r = 0.
  K2  Rescaled oblate-Flamm base in E^4: g = (1/Xi)*g_oblate + W'(r)^2 dr^2 with
      W'(r)^2 = r^2*V_eff^2/Delta_r. Exact eigenvalues:
        lambda_r = 1/(1 - x_eff^2), x_eff^2 = V_eff^2*a^2*cos^2/Sigma,
        lambda_theta - 1 = ell*a^2*sin^2/Delta_theta,
        lambda_phi - 1 = V_M^2*a^2*sin^2/(Xi*Sigma)  (cosmological ell*r^2 cancels!).
  K3  Exact analytic proof of s_res^2 <= V_eff^2*a^2/r^2 everywhere on [r_+, r_c]:
      Sigma*(1 - x_eff^2) = r^2 + (1 - V_eff^2)*a^2*cos^2 >= r^2 and
      V_eff^2 - (ell*r^2 + V_M^2/Xi) = ell*a^2*(1 - ell*r^2)/Xi >= 0.
  K4  Pure de Sitter (M = q = 0) in oblate BL coordinates is the exact round 3-sphere
      S^3(1/sqrt(ell)) in E^4 (R^2 + Z^2 + W^2 = 1/ell, induced metric = g_dS).
      Keeping (R, Z) with g_tt = Sigma/Delta_theta and g_rt = 0 rigidly locks W to S^3.
      Lifting S^3 radially into E^5 by W_5'(r)^2 = r^2/Delta_r - r^2/Delta_r0 restores
      lambda_theta = 1, lambda_r = 1/(1 - V_dS^2*a^2*cos^2/Sigma),
      lambda_phi - 1 = V_dS^2*((1 - ell*r^2)/Xi)*a^2*sin^2/Sigma,
      proving s_dS^2 <= V_dS^2*a^2/r^2 on [r_+, r_c] (with s_dS = 0 on pure dS).
  K5  Numerical sweep over 5,000 random sub-extremal Kerr-Newman-de Sitter points in
      (r_+, r_c): both bases are short (all lambda_i >= 1), W'^2 > 0,
      s_res^2 <= V_eff^2*a^2/r^2 and s_dS^2 <= V_dS^2*a^2/r^2 throughout.

Pre-registered failing controls (must detect violation):
  C1  Unscaled oblate-Flamm in E^4 is NOT short for ell > 0: lambda_theta = 1/Delta_theta < 1.
  C2  Bare bound s_res^2 <= V^2*a^2/r^2 FAILS on Kerr-de Sitter (exact rational
      counterexample at M=1, a=99/100, q=0, ell=1/10000, r=46, cos^2(theta)=2/5,
      plus exact symbolic failure on pure dS for ell*r^2 < 1/(2 + ell*a^2)).
  C3  Rescaled E^4 base fails shortness in AdS (ell < 0): lambda_theta = Xi/Delta_theta < 1.
"""
import sys
import numpy as np
import sympy as sp

res = []


def check(name, ok, detail):
    res.append(bool(ok))
    print("[%s] %s %s" % ("PASS" if ok else "FAIL", name, detail), flush=True)


# Symbolic setup with c2 = cos^2(theta), s2 = 1 - c2 (purely rational)
r, c2, a, M, q, L = sp.symbols("r c2 a M q ell", positive=True)
s2 = 1 - c2
Xi = 1 + L * a**2
Dth = 1 + L * a**2 * c2
Sig = r**2 + a**2 * c2
Dr0 = (r**2 + a**2) * (1 - L * r**2)
Dr = Dr0 - 2 * M * r + q**2

V2_M = (2 * M * r - q**2) / (r**2 + a**2)
V2 = sp.cancel(1 - Dr / (r**2 + a**2))
Veff2 = sp.cancel(1 - Dr / (Xi * (r**2 + a**2)))
VdS2 = sp.cancel(1 - Dr / Dr0)

# Boyer-Lindquist spatial 3-metric components of Kerr-Newman-de Sitter
h_rr = Sig / Dr
h_tt = Sig / Dth
h_pp_over_s2 = sp.cancel(((r**2 + a**2)**2 * Dth - a**2 * Dr * s2) / (Xi**2 * Sig))

# --- K1: Horizon speeds ---
d_sym = sp.symbols("d", real=True)
# Substitute Dr = d via q^2 = 2*M*r - Dr0 + d
sub_Dr = {q**2: 2 * M * r - Dr0 + d_sym}
k1_v2 = sp.cancel(V2 - (L * r**2 + V2_M))
k1_veff = sp.cancel(Veff2 - (V2 + L * a**2) / Xi)
k1_vds = sp.cancel(VdS2 - (2 * M * r - q**2) / Dr0)
k1_hor = [
    sp.cancel(expr.subs(sub_Dr).subs(d_sym, 0) - 1)
    for expr in (V2, Veff2, VdS2)
]
check(
    "K1",
    k1_v2 == 0 and k1_veff == 0 and k1_vds == 0 and all(e == 0 for e in k1_hor),
    "V^2 = ell*r^2 + V_M^2, V_eff^2 = (V^2+ell*a^2)/Xi, V_dS^2 = (2Mr-q^2)/Dr0; all = 1 on Dr = 0",
)

# --- K2: Rescaled oblate-Flamm base in E^4 ---
Wp2_res = sp.cancel(r**2 * Veff2 / Dr)
Wp2_res_alt = sp.cancel(r**2 / Dr - r**2 / (Xi * (r**2 + a**2)))
g_rr_res = sp.cancel(Sig / (Xi * (r**2 + a**2)) + Wp2_res)
lam_r_res = sp.cancel(h_rr / g_rr_res)
lam_t_res = sp.cancel(h_tt / (Sig / Xi))
lam_p_res = sp.cancel(h_pp_over_s2 / ((r**2 + a**2) / Xi))
x_eff2 = Veff2 * a**2 * c2 / Sig

k2_checks = [
    sp.cancel(Wp2_res - Wp2_res_alt),
    sp.cancel(lam_r_res - 1 / (1 - x_eff2)),
    sp.cancel((lam_t_res - 1) - L * a**2 * s2 / Dth),
    sp.cancel((lam_p_res - 1) - V2_M * a**2 * s2 / (Xi * Sig)),
]
check(
    "K2",
    all(e == 0 for e in k2_checks),
    "rescaled E^4: lam_r = 1/(1-x_eff^2), lam_t-1 = ell*a^2*sin^2/Dth, lam_p-1 = V_M^2*a^2*sin^2/(Xi*Sig)",
)

# --- K3: Analytic proof of s_res^2 <= V_eff^2 * a^2 / r^2 ---
id_radial = sp.cancel(Sig * (1 - x_eff2) - (r**2 + (1 - Veff2) * a**2 * c2))
id_ang = sp.cancel(Veff2 - (L * r**2 + V2_M / Xi) - L * a**2 * (1 - L * r**2) / Xi)
id_gap = sp.cancel((Veff2 - V2) - L * a**2 * Dr / (Xi * (r**2 + a**2)))
check(
    "K3",
    id_radial == 0 and id_ang == 0 and id_gap == 0,
    "3-line proof identities hold exactly -> s_res^2 <= V_eff^2*a^2/r^2 whenever Dr >= 0 & 1 - ell*r^2 >= 0",
)

# --- K4: Pure dS S^3 in E^4, rigidity, and E^5 radial lift ---
th = sp.symbols("theta", positive=True)
R_emb = sp.sqrt((r**2 + a**2) / Xi) * sp.sin(th)
Z_emb = r * sp.cos(th)
W_emb = sp.sqrt((1 - L * r**2) * (1 + L * a**2 * sp.cos(th)**2) / (L * Xi))

sphere_eq = sp.simplify(R_emb**2 + Z_emb**2 + W_emb**2 - 1 / L)
g_rr_S3 = sp.simplify(sp.diff(R_emb, r)**2 + sp.diff(Z_emb, r)**2 + sp.diff(W_emb, r)**2)
g_tt_S3 = sp.simplify(sp.diff(R_emb, th)**2 + sp.diff(Z_emb, th)**2 + sp.diff(W_emb, th)**2)
g_rt_S3 = sp.simplify(
    sp.diff(R_emb, r) * sp.diff(R_emb, th)
    + sp.diff(Z_emb, r) * sp.diff(Z_emb, th)
    + sp.diff(W_emb, r) * sp.diff(W_emb, th)
)
Dth_th = 1 + L * a**2 * sp.cos(th)**2
Sig_th = r**2 + a**2 * sp.cos(th)**2
# Rigidity: if W_new = W_emb + C(r) keeps g_tt = Sig/Dth, then g_rt = C'(r) * dW_emb/dth
W_th_nonzero = sp.simplify(sp.diff(W_emb, th)) != 0

# E^5 radial lift over S^3
Wp2_dS = sp.cancel(r**2 / Dr - r**2 / Dr0)
g_rr_dS = sp.cancel(Sig / Dr0 + Wp2_dS)
lam_r_dS = sp.cancel(h_rr / g_rr_dS)
lam_p_dS = lam_p_res
s2_dS = sp.cancel((lam_r_dS - 1) + (lam_p_dS - 1))

k4_checks = [
    sphere_eq == 0,
    sp.simplify(g_rr_S3 - Sig_th / Dr0) == 0,
    sp.simplify(g_tt_S3 - Sig_th / Dth_th) == 0,
    g_rt_S3 == 0,
    W_th_nonzero,
    sp.cancel(lam_r_dS - 1 / (1 - VdS2 * a**2 * c2 / Sig)) == 0,
    sp.cancel((lam_p_dS - 1) - VdS2 * ((1 - L * r**2) / Xi) * a**2 * s2 / Sig) == 0,
    sp.cancel(s2_dS.subs({M: 0, q: 0})) == 0,
]
check(
    "K4",
    all(k4_checks),
    "pure dS = round S^3(1/sqrt(ell)) in E^4 (rigid); S^3 + E^5 lift gives lam_t=1, s_dS^2 <= V_dS^2*a^2/r^2, s_dS(M=q=0)=0",
)

# --- K5: Numerical sweep over 5,000 random sub-extremal KNdS points in (r_+, r_c) ---
s2_res = sp.cancel(lam_r_res + lam_t_res + lam_p_res - 3)
f_num = sp.lambdify(
    (r, c2, a, M, q, L),
    [lam_r_res, lam_t_res, lam_p_res, Wp2_res, s2_res, Veff2 * a**2 / r**2,
     lam_r_dS, lam_p_dS, Wp2_dS, s2_dS, VdS2 * a**2 / r**2],
    "numpy",
)
rng = np.random.default_rng(20261226)
samples = 0
min_lam_res = 9.0
min_lam_dS = 9.0
min_Wp2 = 9.0
max_gap_res = -9.0
max_gap_dS = -9.0
while samples < 5000:
    Mv = 1.0
    Lv = float(10.0 ** rng.uniform(-6.0, -1.4))
    av = float(rng.uniform(0.01, 1.05))
    qv = float(rng.uniform(0.0, 0.85))
    coeffs = [-Lv, 0.0, 1.0 - Lv * av**2, -2.0 * Mv, av**2 + qv**2]
    roots = sorted([z.real for z in np.roots(coeffs) if abs(z.imag) < 1e-9 and z.real > 0])
    if len(roots) < 3:
        continue
    rp, rc = roots[1], roots[2]
    if rc - rp < 1e-3:
        continue
    # Ensure physical domain 2*M*r_+ > q^2 (always true for sub-extremal KNdS outer horizon)
    if 2.0 * Mv * rp <= qv**2:
        continue
    u_r = rng.uniform(1e-4, 1.0 - 1e-4)
    rv = rp + u_r * (rc - rp)
    c2v = float(rng.uniform(0.0, 1.0))
    lr, lt, lp, wp_r, s2r, br, lrd, lpd, wp_d, s2d, bd = [
        float(v) for v in f_num(rv, c2v, av, Mv, qv, Lv)
    ]
    min_lam_res = min(min_lam_res, lr, lt, lp)
    min_lam_dS = min(min_lam_dS, lrd, lpd)
    min_Wp2 = min(min_Wp2, wp_r, wp_d)
    max_gap_res = max(max_gap_res, s2r - br)
    max_gap_dS = max(max_gap_dS, s2d - bd)
    samples += 1

check(
    "K5",
    min_lam_res >= 1.0 - 1e-12
    and min_lam_dS >= 1.0 - 1e-12
    and min_Wp2 > 0.0
    and max_gap_res <= 1e-12
    and max_gap_dS <= 1e-12,
    "5000 KNdS points: min_lam_E4=%.12f, min_lam_E5=%.12f, max(s_res^2-Veff^2a^2/r^2)=%+.2e, max(s_dS^2-VdS^2a^2/r^2)=%+.2e"
    % (min_lam_res, min_lam_dS, max_gap_res, max_gap_dS),
)

# --- C1 (Control): Unscaled oblate-Flamm in E^4 fails shortness ---
lam_t_unscaled = sp.cancel(h_tt / Sig)
c1_val = lam_t_unscaled.subs({a: sp.Rational(1, 2), L: sp.Rational(1, 100), c2: sp.Rational(1, 2)})
check(
    "C1",
    sp.cancel(lam_t_unscaled - 1 / Dth) == 0 and c1_val < 1,
    "unscaled E^4 base has lam_t = 1/Dth = %s < 1 (not short)" % c1_val,
)

# --- C2 (Control): Bare bound s_res^2 <= V^2*a^2/r^2 FAILS on Kerr-de Sitter ---
pt_kds = {
    M: sp.Integer(1),
    a: sp.Rational(99, 100),
    q: sp.Integer(0),
    L: sp.Rational(1, 10000),
    r: sp.Integer(46),
    c2: sp.Rational(2, 5),
}
dr_pt = sp.Rational(Dr.subs(pt_kds))
diff_pt = sp.Rational((s2_res - V2 * a**2 / r**2).subs(pt_kds))
ratio_pt = float((s2_res / (V2 * a**2 / r**2)).subs(pt_kds))
# Also check exact symbolic pure-dS formula for s_res^2 - V^2*a^2/r^2
pds_diff = sp.factor((s2_res - V2 * a**2 / r**2).subs({M: 0, q: 0}))
pds_pt = sp.Rational(pds_diff.subs({a: sp.Rational(4, 5), L: sp.Rational(1, 10), r: sp.Integer(1), c2: sp.Rational(1, 2)}))
check(
    "C2",
    dr_pt > 0 and diff_pt > 0 and pds_pt > 0,
    "bare V^2 bound FAILS in exact rationals: KdS(M=1,a=0.99,ell=1e-4,r=46,c2=2/5) has Dr=%.2f>0, s_res^2/(V^2a^2/r^2)=%.6f>1; pure dS excess=%s>0"
    % (float(dr_pt), ratio_pt, pds_pt),
)

# --- C3 (Control): Rescaled E^4 base fails shortness in AdS (ell < 0) ---
lam_t_ads = lam_t_res.subs({a: sp.Rational(7, 10), L: sp.Rational(-1, 20), c2: sp.Rational(1, 2)})
check(
    "C3",
    lam_t_ads < 1,
    "AdS (ell=-1/20, a=7/10, c2=1/2): lam_t_res = %s < 1 (shortness fails for Lambda < 0)" % lam_t_ads,
)

print("SUMMARY: %d/%d PASS" % (sum(res), len(res)))
print("OVERALL:", "PASS" if all(res) else "FAIL")
sys.exit(0 if all(res) else 1)
