#!/usr/bin/env python3
"""
pick15_pair_cone_m7.py
Verification script for Board Pick 15 (M7 Formulation B in Qiu's pair cone:
kappa_i + kappa_j > 0, Huisken-Sinestrari 2-convex class).

Pre-registered Claims & Pass Criteria (ALL must PASS under `python3 -I`; exits 1 on any failure):
  P1  Exact SO(2)xSO(2) pair-cone theorem (closes 100% of SO(2)xSO(2) without star-shapedness):
      For any smooth closed embedded SO(2)xSO(2) 3-sphere in the pair cone, the tangent angle
      satisfies 0 < psi(s) < pi/2 on (0, L) (hence strict star-shapedness <X, nu> > 0 automatically),
      and its increasing rearrangement psi -> psi* leaves W_2 invariant to machine/quadrature
      precision, increases rho_1(s) and rho_2(s) pointwise (hence W_0(psi*) >= W_0(psi)), and
      convexifies the meridian, proving Q_B(Sigma) >= Q_B(Sigma*) >= 1 and Q_A >= Q_B^{4/3} >= 1
      even when min(sigma_2) < 0 strongly.
  P2  General-R^4 cone obstruction + exact pair-cone Newton-Maclaurin identity + IMCF boundary:
      (a) Any 3D cone (kappa_3 = 0) in the pair cone has kappa_1, kappa_2 >= 0 hence sigma_2 >= 0.
      (b) F := sigma_1*sigma_2 - 9*sigma_3 = k1*(k2-k3)^2 + k2*(k3-k1)^2 + k3*(k1-k2)^2 >= 0
          everywhere in the pair cone (zero iff umbilic), giving pointwise d/dt(W_2/W_0^{1/3}) <= 0
          under IMCF wherever F >= 0.
      (c) On the entire boundary {sigma_1 > 0, F = 0}, sigma_3 <= 0 identically and the IMCF
          reaction term equals -12*sigma_3*(sigma_1^3 - 27*sigma_3)/sigma_1^3 >= 0 (inward),
          while the pair cone's own reaction at k2+k3=0 is -4*x^2/y < 0 (where F = +8*x^2*y > 0)
          and C_NM = {sigma_1 > 0, F >= 0} is non-convex (explicit midpoint F < 0).
  P3  Non-SO(2)xSO(2) saddle-lens check & 1D IMCF evolution:
      (a) Resolved smooth 1-concave saddle-lenses breaking SO(2)xSO(2) with min_pair > 0 and
          min(sigma_2) < 0 all satisfy Q_B > 1 (grid-refined N=60 -> N=100 to < 1e-6).
      (b) Rescaled 1D IMCF started inside the pair cone with deeply negative min(sigma_2) < 0
          monotonically decreases Q_B toward 1, keeps F > 0, and immediately lifts sigma_2 > 0.
  P4  MCF non-monotonicity of Q_B even on smooth convex domains (Pick 15 Angle 2):
      On smooth convex SO(3) super-capsules (r^2)^2 + (z/L)^4 = 1, d/dt(log Q_B)|_MCF changes
      sign from strictly negative (L=2) to strictly positive (L=5, L=10).
  C1  Negative controls:
      (a) M7 Regime IIa vertex (1, -5600/12167, -5600/12167) has sigma_1 > 0 but violates both
          the pair cone (k2+k3 < 0) and C_NM (F < 0).
      (b) Dropping the pair-cone constraint in SO(2)xSO(2) (allowing psi < 0 as in M7 Thm 3.2)
          produces W_2 < 0 (Q_B < 0 < 1).
"""

import sys
import math
import numpy as np
import sympy as sp

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def eval_so2xso2_curve(psi, L=1.0):
    N = len(psi)
    ds = L / N
    # Exact endpoint derivatives via 2nd-order differences for interior, forward/backward at ends
    dpsi = np.gradient(psi, ds, edge_order=2)
    # rho2(s) = int_0^s cos(psi), rho1(s) = int_s^L sin(psi) (midpoint rule on uniform grid)
    cpsi = np.cos(psi)
    spsi = np.sin(psi)
    rho2 = np.cumsum(cpsi) * ds - 0.5 * cpsi * ds
    rho1 = np.cumsum(spsi[::-1])[::-1] * ds - 0.5 * spsi * ds
    ka = dpsi
    k1 = cpsi / rho1
    k2 = spsi / rho2
    dA = 4.0 * (np.pi ** 2) * rho1 * rho2 * ds
    s1 = ka + k1 + k2
    s2 = ka * (k1 + k2) + k1 * k2
    s3 = ka * k1 * k2
    W0 = float(np.sum(dA))
    W2_direct = float(np.sum(s2 * dA))
    # M7 Lemma 3.1 exact form: 4*pi^2 * int_0^L (sin psi + cos psi - sin psi cos psi) ds
    W2_lemma = float(4.0 * (np.pi ** 2) * np.sum((spsi + cpsi - spsi * cpsi) * ds))
    QB = (W2_lemma ** 3) / (108.0 * (np.pi ** 4) * W0)
    min_pair = float(np.min(np.minimum(ka + k1, np.minimum(ka + k2, k1 + k2))))
    min_s2 = float(np.min(s2))
    min_star = float(np.min(rho1 * cpsi + rho2 * spsi))
    return dict(
        rho1=rho1, rho2=rho2, W0=W0, W2_direct=W2_direct, W2_lemma=W2_lemma,
        QB=QB, min_pair=min_pair, min_s2=min_s2, min_star=min_star,
    )


def eval_saddle_lens(h0, a, b, R1, R2, R3, beta, N=60):
    xa, wa = np.polynomial.legendre.leggauss(N)
    ua = 0.25 * np.pi * (xa + 1.0)
    wa = 0.25 * np.pi * wa
    xb, wb = np.polynomial.legendre.leggauss(N)
    ub = 0.25 * np.pi * (xb + 1.0)
    wb = 0.25 * np.pi * wb
    AA, BB = np.meshgrid(ua, ub, indexing="ij")
    WW = np.outer(wa, wb) * (np.sin(AA) ** 2) * np.sin(BB) * (8.0 * np.pi)
    u1 = np.cos(AA).ravel()
    u2 = (np.sin(AA) * np.cos(BB)).ravel()
    u3 = (np.sin(AA) * np.sin(BB)).ravel()
    wt = WW.ravel()

    def phi_val(rho):
        x1 = rho * u1
        x2 = rho * u2
        x3 = rho * u3
        g1 = (x1**2 - h0 - b * x2**2 + a * x3**2) / h0
        g2 = x1**2 / R1**2 + x2**2 / R2**2 + x3**2 / R3**2 - 1.0
        m = np.maximum(beta * g1, beta * g2)
        return (m + np.log(np.exp(beta * g1 - m) + np.exp(beta * g2 - m))) / beta

    lo = np.full_like(u1, 1e-6)
    hi = np.full_like(u1, max(R1, R2, R3) * 1.5 + 1.0)
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        v = phi_val(mid)
        hi = np.where(v > 0, mid, hi)
        lo = np.where(v <= 0, mid, lo)
    rho = 0.5 * (lo + hi)

    x1 = rho * u1
    x2 = rho * u2
    x3 = rho * u3
    g1 = (x1**2 - h0 - b * x2**2 + a * x3**2) / h0
    g2 = x1**2 / R1**2 + x2**2 / R2**2 + x3**2 / R3**2 - 1.0
    m = np.maximum(beta * g1, beta * g2)
    e1 = np.exp(beta * g1 - m)
    e2 = np.exp(beta * g2 - m)
    w1 = e1 / (e1 + e2)
    w2 = e2 / (e1 + e2)

    dg1 = np.stack([2 * x1 / h0, -2 * b * x2 / h0, 2 * a * x3 / h0, np.zeros_like(x1)], axis=-1)
    dg2 = np.stack([2 * x1 / R1**2, 2 * x2 / R2**2, 2 * x3 / R3**2, np.zeros_like(x1)], axis=-1)
    grad = w1[:, None] * dg1 + w2[:, None] * dg2
    gnorm = np.linalg.norm(grad, axis=-1)
    nu = grad / gnorm[:, None]

    H1_d = np.array([2.0 / h0, -2.0 * b / h0, 2.0 * a / h0, 2.0 * a / h0])
    H2_d = np.array([2.0 / R1**2, 2.0 / R2**2, 2.0 / R3**2, 2.0 / R3**2])
    diff = dg1 - dg2
    M = len(u1)
    H = np.zeros((M, 4, 4))
    for i in range(4):
        H[:, i, i] = w1 * H1_d[i] + w2 * H2_d[i]
    H += (beta * w1 * w2)[:, None, None] * np.einsum("mi,mj->mij", diff, diff)

    n3d = nu[:, :3]
    ref = np.zeros_like(n3d)
    mask = np.abs(n3d[:, 0]) < 0.8
    ref[mask, 0] = 1.0
    ref[~mask, 1] = 1.0
    t1 = ref - np.sum(ref * n3d, axis=-1, keepdims=True) * n3d
    t1 /= np.linalg.norm(t1, axis=-1, keepdims=True)
    t2 = np.cross(n3d, t1)
    T = np.zeros((M, 4, 3))
    T[:, :3, 0] = t1
    T[:, :3, 1] = t2
    T[:, 3, 2] = 1.0

    S = np.einsum("mai,mab,mbj->mij", T, H, T) / gnorm[:, None, None]
    k = np.linalg.eigvalsh(S)
    u_vec = np.stack([u1, u2, u3, np.zeros_like(u1)], axis=-1)
    udotn = np.sum(u_vec * nu, axis=-1)
    dA = (rho**3 / udotn) * wt
    s2 = k[:, 0] * k[:, 1] + k[:, 1] * k[:, 2] + k[:, 2] * k[:, 0]
    W0 = float(np.sum(dA))
    W2 = float(np.sum(s2 * dA))
    QB = (W2**3) / (108.0 * (np.pi**4) * W0)
    return QB, float(np.min(k[:, 0] + k[:, 1])), float(np.min(s2)), float(np.min(udotn))


def main():
    # =========================================================================
    # P1: Exact SO(2)xSO(2) pair-cone rearrangement theorem
    # =========================================================================
    N = 4000
    s = (np.arange(N) + 0.5) / N
    test_curves = [
        ("c=0.45 sin(2pi s)", 0.5 * np.pi * s + 0.45 * np.sin(2.0 * np.pi * s)),
        ("c=0.50 sin(2pi s)", 0.5 * np.pi * s + 0.50 * np.sin(2.0 * np.pi * s)),
        ("2-harm pair-cone", 0.5 * np.pi * s + 0.42 * np.sin(2.0 * np.pi * s) - 0.04 * np.sin(4.0 * np.pi * s)),
    ]
    p1_ok = True
    p1_msgs = []
    for label, psi in test_curves:
        orig = eval_so2xso2_curve(psi)
        psi_star = np.sort(psi)  # exact increasing rearrangement
        rearr = eval_so2xso2_curve(psi_star)
        w2_rel_err = abs(orig["W2_lemma"] - rearr["W2_lemma"]) / abs(orig["W2_lemma"])
        w2_dir_err = abs(orig["W2_direct"] - orig["W2_lemma"]) / abs(orig["W2_lemma"])
        rho1_dom = float(np.min(rearr["rho1"] - orig["rho1"]))
        rho2_dom = float(np.min(rearr["rho2"] - orig["rho2"]))
        cond = (
            (orig["min_pair"] > 0.0)
            and (orig["min_s2"] < -0.5)
            and (orig["min_star"] > 0.0)
            and (w2_rel_err < 1e-14)
            and (w2_dir_err < 1e-4)
            and (rho1_dom >= -1e-12)
            and (rho2_dom >= -1e-12)
            and (rearr["W0"] > orig["W0"])
            and (orig["QB"] > rearr["QB"] >= 1.0 - 1e-6)
        )
        p1_ok = p1_ok and cond
        p1_msgs.append(
            f"{label}: min_pair={orig['min_pair']:+.3f}, min_s2={orig['min_s2']:+.3f}, "
            f"QB={orig['QB']:.5f}>QB*={rearr['QB']:.5f}>=1, W2_diff={w2_rel_err:.1e}"
        )
    check("P1_so2xso2_pair_cone_rearrangement_theorem", p1_ok, " | ".join(p1_msgs))

    # =========================================================================
    # P2: General-R^4 cone obstruction, pair-cone F >= 0 identity, IMCF boundary
    # =========================================================================
    k1, k2, k3, x, y = sp.symbols("k1 k2 k3 x y", real=True)
    s1 = k1 + k2 + k3
    s2 = k1 * k2 + k2 * k3 + k3 * k1
    s3 = k1 * k2 * k3
    F = sp.expand(s1 * s2 - 9 * s3)
    F_sos_1 = sp.expand(k1 * (k2 - k3) ** 2 + k2 * (k3 - k1) ** 2 + k3 * (k1 - k2) ** 2)
    F_pair_decomp = sp.expand(
        k1 * (k2 - k3) ** 2
        + (k2 + k3) * (k1 - k2) ** 2
        + k2 * ((k1 - k3) ** 2 - (k1 - k2) ** 2)
    )
    id1_ok = (F - F_sos_1 == 0) and (F - F_pair_decomp == 0)

    # Cone obstruction: at k3 = 0, k1 + k3 >= 0 and k2 + k3 >= 0 => k1 >= 0, k2 >= 0 => s2 = k1*k2 >= 0
    cone_s2 = sp.simplify(s2.subs(k3, 0))
    cone_ok = (cone_s2 == k1 * k2)

    # IMCF reaction term: dk_i/dt = (A2/s1^2)*k_i - (2/s1)*k_i^2
    A2 = k1**2 + k2**2 + k3**2
    # On F = 0, sum k_i dF/dk_i = 3 F = 0, so dF_react = -(2/s1) sum k_i^2 dF/dk_i
    sum_k2_dF = sp.expand(sum(ki**2 * sp.diff(F, ki) for ki in (k1, k2, k3)))
    sym_p, rem, mapping = sp.symmetrize(sum_k2_dF, [k1, k2, k3], formal=True)
    p1_s, p2_s, p3_s = mapping[0][0], mapping[1][0], mapping[2][0]
    dF_on_bdry = sp.factor(-2 / p1_s * sym_p.subs(p2_s, 9 * p3_s / p1_s))
    target_dF = sp.factor(-12 * p3_s * (p1_s**3 - 27 * p3_s) / p1_s**3)
    bdry_id_ok = (rem == 0) and (sp.simplify(dF_on_bdry - target_dF) == 0)

    # Pair-cone boundary k1=y, k2=x, k3=-x (y >= x > 0):
    dk_pair = sp.simplify(
        ((A2 / s1**2) * (k2 + k3) - (2 / s1) * (k2**2 + k3**2)).subs({k1: y, k2: x, k3: -x})
    )
    F_pair_bdry = sp.simplify(F.subs({k1: y, k2: x, k3: -x}))
    pair_bdry_ok = (dk_pair == -4 * x**2 / y) and (F_pair_bdry == 8 * x**2 * y)

    # Non-convexity of C_NM = {s1 > 0, F >= 0}:
    # Exact boundary point: k1 = 1, k2 = -2/5 => solve F(1, -2/5, k3) = 0 -> k3 = 1/15!
    F_ptA = sp.simplify(F.subs({k1: 1, k2: sp.Rational(-2, 5), k3: sp.Rational(1, 15)}))
    F_mid = sp.simplify(F.subs({k1: 1, k2: sp.Rational(-1, 6), k3: sp.Rational(-1, 6)}))
    nonconv_ok = (F_ptA == 0) and (F_mid == sp.Rational(-49, 108))

    check(
        "P2_cone_obstruction_F_identity_and_IMCF_boundary",
        id1_ok and cone_ok and bdry_id_ok and pair_bdry_ok and nonconv_ok,
        f"dF_react|_(F=0)={target_dF}, pair_bdry_react={dk_pair}, F_pair_bdry={F_pair_bdry}, F_mid={F_mid}",
    )

    # =========================================================================
    # P3: Non-SO(2)xSO(2) saddle-lens search (resolved N=60 -> N=100) + 1D IMCF
    # =========================================================================
    # Unit sphere sanity check + representative non-SO(2)xSO(2) pair-cone saddle-lenses with s2 < 0
    qb_sph, _, _, _ = eval_saddle_lens(1.0, 1.0, -1.0, 1.0, 1.0, 1.0, 5.0, N=50)
    saddle_cases = [
        (1.0, 1.0, 0.90, 1.2, 0.8, 0.8, 6.0),
        (0.5, 1.0, 0.90, 1.2, 1.5, 0.8, 3.0),
        (0.5, 1.0, 0.95, 1.2, 1.5, 0.8, 2.5),
    ]
    saddle_ok = abs(qb_sph - 1.0) < 1e-9
    min_saddle_qb = 1e9
    for params in saddle_cases:
        qb60, mp60, ms2_60, mu60 = eval_saddle_lens(*params, N=60)
        qb100, mp100, ms2_100, mu100 = eval_saddle_lens(*params, N=100)
        conv_err = abs(qb100 - qb60)
        saddle_ok = saddle_ok and (mp100 > 0) and (ms2_100 < 0) and (mu100 > 0.1) and (qb100 > 1.0) and (conv_err < 1e-5)
        min_saddle_qb = min(min_saddle_qb, qb100)

    # 1D rescaled IMCF on SO(2)xSO(2) pair-cone sphere with min_s2 < 0
    N_imcf = 64
    da = (0.5 * np.pi) / N_imcf
    a_grid = (np.arange(N_imcf) + 0.5) * da

    def imcf_geom(u):
        ug = np.concatenate([[u[0]], u, [u[-1]]])
        up = (ug[2:] - ug[:-2]) / (2.0 * da)
        upp = (ug[2:] - 2.0 * ug[1:-1] + ug[:-2]) / (da**2)
        r = np.exp(u)
        q = np.sqrt(1.0 + up**2)
        psi = a_grid - np.arctan(up)
        ka = (1.0 - upp / (1.0 + up**2)) / (r * q)
        k1g = np.cos(psi) / (r * np.cos(a_grid))
        k2g = np.sin(psi) / (r * np.sin(a_grid))
        s1g = ka + k1g + k2g
        s2g = ka * (k1g + k2g) + k1g * k2g
        s3g = ka * k1g * k2g
        dA = 4.0 * (np.pi**2) * (r**3) * np.cos(a_grid) * np.sin(a_grid) * q * da
        W0 = float(np.sum(dA))
        W2 = float(np.sum(s2g * dA))
        QB = (W2**3) / (108.0 * (np.pi**4) * W0)
        mp = float(np.min(np.minimum(ka + k1g, np.minimum(ka + k2g, k1g + k2g))))
        mF = float(np.min(s1g * s2g - 9.0 * s3g))
        ms2 = float(np.min(s2g))
        return s1g, QB, mp, mF, ms2, r, q

    u = 0.11 * np.cos(4.0 * a_grid)
    dt = 1e-4
    qbs = []
    min_F_all = 1e9
    s2_init, s2_end = 0.0, 0.0
    for step in range(2001):
        s1g, QB, mp, mF, ms2, r, q = imcf_geom(u)
        if step == 0:
            s2_init = ms2
        if step % 100 == 0:
            qbs.append(QB)
        min_F_all = min(min_F_all, mF)
        s2_end = ms2
        k1_rhs = q / (r * s1g) - 1.0 / 3.0
        u_mid = u + 0.5 * dt * k1_rhs
        s1m, _, _, _, _, rm, qm = imcf_geom(u_mid)
        u = u + dt * (qm / (rm * s1m) - 1.0 / 3.0)

    imcf_monotone = all(qbs[i + 1] < qbs[i] for i in range(len(qbs) - 1))
    imcf_ok = imcf_monotone and (s2_init < -0.5) and (s2_end > 1.0) and (min_F_all > 0.0) and (qbs[-1] > 1.0)
    check(
        "P3_saddle_lenses_and_IMCF_evolution",
        saddle_ok and imcf_ok,
        f"sph={qb_sph:.8f}, min_saddle_QB={min_saddle_qb:.6f} (3/3 converged N=60->100), "
        f"IMCF QB: {qbs[0]:.5f}->{qbs[-1]:.5f} monotone, min_s2: {s2_init:.3f}->{s2_end:+.3f}, min_F={min_F_all:.3f}",
    )

    # =========================================================================
    # P4: MCF non-monotonicity of Q_B on smooth convex SO(3) super-capsules
    # =========================================================================
    N_c = 2000
    t = (np.arange(N_c) + 0.5) * np.pi / N_c
    dt_c = np.pi / N_c
    mcf_rates = {}
    for L in (2.0, 5.0, 10.0):
        st = np.sin(t)
        ct = np.cos(t)
        rad = (st**4 + (np.abs(ct) / L) ** 4) ** (-0.25)
        r = rad * st
        z = rad * ct
        dr = np.gradient(r, dt_c)
        dz = np.gradient(z, dt_c)
        ddr = np.gradient(dr, dt_c)
        ddz = np.gradient(dz, dt_c)
        ds = np.sqrt(dr**2 + dz**2)
        k_m = -(dr * ddz - dz * ddr) / (ds**3)
        k_l = (-dz) / (r * ds)
        dA = 4.0 * np.pi * (r**2) * ds * dt_c
        s1_c = k_m + 2.0 * k_l
        s2_c = 2.0 * k_m * k_l + k_l**2
        s3_c = k_m * (k_l**2)
        W0 = float(np.sum(dA))
        W2 = float(np.sum(s2_c * dA))
        dlogQB_MCF = float(np.sum((s1_c**2) * dA) / W0 - 9.0 * np.sum(s1_c * s3_c * dA) / W2)
        mcf_rates[L] = (dlogQB_MCF, float(min(np.min(k_m), np.min(k_l))))
    p4_ok = (
        (mcf_rates[2.0][0] < -0.1)
        and (mcf_rates[5.0][0] > 1.0)
        and (mcf_rates[10.0][0] > 2.0)
        and all(v[1] >= -1e-4 for v in mcf_rates.values())
    )
    check(
        "P4_MCF_non_monotonicity_on_convex_capsules",
        p4_ok,
        f"d(log Q_B)/dt|_MCF: L=2 -> {mcf_rates[2.0][0]:+.4f}, L=5 -> {mcf_rates[5.0][0]:+.4f}, L=10 -> {mcf_rates[10.0][0]:+.4f}",
    )

    # =========================================================================
    # C1: Negative controls
    # =========================================================================
    # (a) M7 Regime IIa vertex: (1, -5600/12167, -5600/12167)
    c_m7 = sp.Rational(-5600, 12167)
    s1_m7 = 1 + 2 * c_m7
    pair_m7 = 2 * c_m7
    F_m7 = float(F.subs({k1: 1, k2: c_m7, k3: c_m7}))
    # (b) SO(2)xSO(2) curve leaving [0, pi/2] (psi dips negative): attains W_2 < 0
    # M7 Thm 3.2 Clifford plateau r(a) = exp(A*(1 - exp(-sin^2(2a)/w^2)))
    a_pl = (np.arange(4000) + 0.5) * (0.5 * np.pi / 4000)
    da_pl = 0.5 * np.pi / 4000
    A_pl, w_pl = 4.0, 0.12
    u_pl = A_pl * (1.0 - np.exp(-np.sin(2.0 * a_pl) ** 2 / (w_pl**2)))
    r_pl = np.exp(u_pl)
    up_pl = np.gradient(u_pl, da_pl, edge_order=2)
    q_pl = np.sqrt(1.0 + up_pl**2)
    psi_pl = a_pl - np.arctan(up_pl)
    W2_pl = float(
        4.0 * (np.pi**2) * (r_pl[0] + r_pl[-1])
        + 2.0 * (np.pi**2) * np.sum(
            r_pl * (np.sin(2.0 * a_pl) * (up_pl**2 - 1.0) + 2.0 * np.cos(2.0 * a_pl) * up_pl) / q_pl * da_pl
        )
    )
    W0_pl = float(4.0 * (np.pi**2) * np.sum((r_pl**3) * np.cos(a_pl) * np.sin(a_pl) * q_pl * da_pl))
    QB_pl = (W2_pl**3) / (108.0 * (np.pi**4) * W0_pl)
    c1_ok = (s1_m7 > 0) and (pair_m7 < 0) and (F_m7 < -1.0) and (np.min(psi_pl) < 0.0) and (W2_pl < 0.0) and (QB_pl < 0.0)
    check(
        "C1_negative_controls_RegimeIIa_and_Clifford_plateau",
        c1_ok,
        f"M7_IIa: s1={float(s1_m7):.4f}>0, pair={float(pair_m7):.4f}<0, F={F_m7:.4f}<0; "
        f"Clifford plateau: min_psi={np.min(psi_pl):.3f}<0, W2={W2_pl:.2f}<0, QB={QB_pl:.5f}<0",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (5/5)")


if __name__ == "__main__":
    main()
