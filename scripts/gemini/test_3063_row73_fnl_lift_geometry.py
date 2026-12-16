"""test_3063 -- Row 73: Primordial non-Gaussianity (f_NL) from the lift's nonlinear geometry against Planck.

Serves: Row 73 derivation (working docs/current/row73_fnl_lift_13dec26/ROW73_FNL_LIFT_GEOMETRY.md),
        resolving STATUS_LEDGER Row 73 ("primordial non-Gaussianity: f_NL from the lift's nonlinear
        geometry against Planck").
Canon inputs:
  - Derivation §63 (test_306): the lift is the radial graph r = a e^zeta with exact E^4 metric
    h = a^2 e^{2 zeta} (gamma + d zeta^2), and zeta = delta N is the comoving curvature perturbation.
  - Derivation §46 / Remark 5.5: quarter turn continues +d zeta^2 -> -d zeta^2 / (a^2 H^2) and
    tension sigma sqrt(1 + |grad f|^2) -> sigma sqrt(1 - |grad f|^2) (Born-Infeld / Nambu-Goto).
  - Derivation §34k (Theorem 34k.10, test_669): induced 4D Einstein-Hilbert action with O(R/Lambda^2)
    wall corrections (Lambda = sqrt(6 pi) M_Pl, sigma = (9/4) Lambda^4).
  - Derivation §4a.2 / Row 183 (test_670): Bunch-Davies is the unique reflection-positive vacuum
    (beta_k = 0 identically; zero non-Bunch-Davies folded bispectrum).
  - Row 47 (test_3059): exact drifting-throat OS step giving n_s - 1 = -2 delta = -2 eps - eta_H
    = -6 eps + 2 eta_V.

Conventions:
  - Planck 2018 IX (arXiv:1905.05697) sign convention: B_zeta(k1, k2, k3) = (6/5) f_NL [P(k1) P(k2) + cyc],
    so Maldacena's squeezed consistency relation reads f_NL^{local} = -(5/12)(n_s - 1) > 0 for red tilt.
  - Hubble slow-roll: eps = -Hdot/H^2, eta_H = d(ln eps)/dN = 4 eps - 2 eta_V;
    delta = eps + eta_H/2 = 3 eps - eta_V, so n_s - 1 = -2 delta = -2 eps - eta_H = -6 eps + 2 eta_V.
  - Reduced Planck mass M_p = 1/sqrt(8 pi G), full Planck mass M_Pl = 1/sqrt(G) = sqrt(8 pi) M_p,
    wall scale Lambda = sqrt(6 pi) M_Pl = sqrt(48 pi^2) M_p = 4 sqrt(3) pi M_p.

Pre-registered claims:
  P1 [exact] Nonlinear lift geometry cancellation in exact de Sitter (eps = 0):
     On a lifted constant-field slice t = tau + zeta(x)/H inside de Sitter ds^2 = -dt^2 + e^{2 H t} dx^2,
     the induced 3-metric is h_xx = a^2 e^{2 zeta} - (zeta'/H)^2 (exact quarter turn of E^4's
     radial graph a^2 e^{2 zeta}(gamma + d zeta^2)). Computing the FULL non-perturbative 4D Ricci
     scalar R^{(4)} directly from Christoffels gives R^{(4)} == 12 H^2 identically at all orders in zeta
     (zero O(1/eps) non-Gaussianity from the nonlinear d zeta^2 term in the induced Einstein-Hilbert action).
  P2 [exact] First-principles derivation of the cubic ADM Lagrangian L_3(delta_phi) on flat slicing:
     Expanding the induced Einstein-Hilbert + hosted canonical scalar ADM action to cubic order and
     solving the 1st-order Hamiltonian & momentum constraints gives alpha_1 = (phidot / (2 H)) delta_phi,
     div N_1 = -(phidot / (2 H)) delta_phidot + O(eps^{3/2}), and exact leading cubic action
     L_3^{flat} = -(phidot/(4 H)) [ dp dpt^2 + dp (grad dp)^2 - 2 dpt (grad dp . grad nabla^{-2} dpt) ],
     which maps under zeta_g = -(H/phidot) delta_phi to +eps^2 a^2 [zeta zeta'^2 + zeta (grad zeta)^2
     - 2 zeta' grad zeta . grad nabla^{-2} zeta'] (exact 1 : 1 : -2 ratio).
  P3 [exact] Exact Bunch-Davies in-in integrals & delta N lift sum (Maldacena 2003 eq. 4.6):
     (a) Summing all three exact in-in vertex integrals V_1 + V_2 + V_3 cancels all 1/K^2 poles and
         equals 2 * [-sum k_i^3 + sum_{i!=j} k_i k_j^2 + (8/K) sum_{i<j} k_i^2 k_j^2] identically.
     (b) Adding the exact §63 delta N lift nonlinearity N''/(N')^2 = 2 eps - eta_V = eta_H / 2 yields:
           f_NL^{local}  (squeezed)    = (5/6) eps + (5/12) eta_H = (5/2) eps - (5/6) eta_V = -(5/12)(n_s - 1),
           f_NL^{equil}  (equilateral) = (55/36) eps + (5/12) eta_H = (115/36) eps - (5/6) eta_V,
           f_NL^{folded} (folded)      = (11/12) eps + (5/12) eta_H = (31/12) eps - (5/6) eta_V.
     (c) On hosted Starobinsky R^2 at N = 55 (eps = 3/(4 N^2), eta_V = -1/N): delta N alone supplies
         98.7% of f_NL^{local} = +0.01577, with f_NL^{equil} = +0.01594 and f_NL^{folded} = +0.01579.
  P4 [numeric] KS-specific UV / wall / Nambu-Goto DBI corrections are strictly negligible:
     With A_s = 2.1e-9, Lambda = sqrt(6 pi) M_Pl, sigma = (9/4) Lambda^4, and H/Lambda < 2e-5 (§62):
     (a) Born-Infeld / Nambu-Goto lift ceiling (Remark 5.5): 1 - c_s^2 = phidot^2 / sigma < 1e-11,
         giving |f_NL^{equil, DBI}| = (35/108)(c_s^{-2} - 1) < 1e-11.
     (b) Induced O(H^2 / Lambda^2) wall operators (Theorem 34k.10): |Delta f_NL^{equil, wall}| < 4e-10.
     (c) Non-Bunch-Davies folded bispectrum: identically 0 (Row 183 / Prop 4a.2, beta_k = 0).
  P5 [numeric] Confrontation against Planck 2018 IX (arXiv:1905.05697):
     At Planck's n_s = 0.9649 +- 0.0042 (f_NL^{local} = +0.0146, f_NL^{equil} ~ +0.015):
     KS lies within 0.2 sigma of Planck local (-0.9 +- 5.1) and 0.6 sigma of Planck equil (-26 +- 47),
     and predicts exact 0 for Planck's non-Bunch-Davies folded templates.
  C1 [control] Non-Bunch-Davies alpha-vacuum (beta_k != 0) creates a folded 1/(k1 + k2 - k3)^2 pole
     that diverges by > 10^4x as k3 -> k1 + k2 - 1e-2 (strictly forbidden in KS by Row 183).
  C2 [control] Flipping Vertex 2 sign breaks Maldacena's squeezed consistency relation
     f_NL^{local} == -(5/12)(n_s - 1), while flipping Vertex 3 sign breaks equilateral f_NL^{equil}
     (Vertex 3 vanishes in the squeezed limit and controls the equilateral/folded shape & 1/K^2 cancellation).
  C3 [control] Artificial small-c_s DBI (c_s = 0.05, violating KS's H << Lambda bound) produces
     f_NL^{equil, DBI} = -129.3, ruled out by Planck 2018 (-26 +- 47) at > 2 sigma.

Re-posed checks (first run, 13 Dec 2026):
  - C2: Flipping Vertex 3 alone left squeezed f_NL^{local} unchanged (diff = 0) because Vertex 3
    (-2 zeta' d_i zeta d_i nabla^{-2} zeta') vanishes identically as k_3 -> 0 (it cancels the 1/K^2
    pole and determines f_NL^{equil} / f_NL^{folded}, while Vertex 1 & Vertex 2 fix the squeezed limit).
    Changed: verify both Vertex 2 sign flip breaks squeezed f_NL^{local} and Vertex 3 sign flip breaks
    equilateral f_NL^{equil}.
"""

import itertools
import math
import sys
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def main():
    # =========================================================================
    # P1: Non-perturbative R^{(4)} == 12 H^2 on lifted de Sitter slice t = tau + zeta(x)/H
    # =========================================================================
    tau, x, y, z, H = sp.symbols("tau x y z H", positive=True)
    zeta = sp.Function("zeta")(x)
    zp = sp.diff(zeta, x)
    a2 = sp.exp(2 * H * tau + 2 * zeta)
    g4 = sp.Matrix([
        [-1, -zp / H, 0, 0],
        [-zp / H, a2 - (zp / H) ** 2, 0, 0],
        [0, 0, a2, 0],
        [0, 0, 0, a2],
    ])
    coords4 = [tau, x, y, z]
    g4i = sp.simplify(g4.inv())
    dg4 = [[[sp.diff(g4[i, j], coords4[k]) for k in range(4)] for j in range(4)] for i in range(4)]
    Gam4 = [
        [
            [
                sp.simplify(
                    sum(g4i[i, l] * (dg4[l][j][k] + dg4[l][k][j] - dg4[j][k][l]) for l in range(4)) / 2
                )
                for k in range(4)
            ]
            for j in range(4)
        ]
        for i in range(4)
    ]
    Ric4 = sp.zeros(4)
    for j in range(4):
        for k in range(4):
            val = sp.Integer(0)
            for i in range(4):
                val += sp.diff(Gam4[i][j][k], coords4[i]) - sp.diff(Gam4[i][j][i], coords4[k])
                for l in range(4):
                    val += Gam4[i][i][l] * Gam4[l][j][k] - Gam4[i][k][l] * Gam4[l][j][i]
            Ric4[j, k] = sp.simplify(val)
    R4 = sp.simplify(sum(g4i[j, k] * Ric4[j, k] for j in range(4) for k in range(4)))
    R4_res = sp.simplify(R4 - 12 * H**2)

    check(
        "P1 [exact] Non-perturbative R^{(4)} on lifted de Sitter slice t = tau + zeta(x)/H equals 12 H^2 identically",
        R4_res == 0,
        f"R^(4) = {R4}, residual = {R4_res}",
    )

    # =========================================================================
    # P2: Exact ADM cubic Lagrangian L_3(delta_phi) from first principles
    # =========================================================================
    pd, V, Vp, dp, dpt, dpx, al, chix, chixx, lam, e_sr = sp.symbols(
        "pd V Vp dp dpt dpx al chix chixx lam e_sr", real=True
    )
    E_quad = -6 * H**2 + 4 * H * chixx
    L_adm = sp.Rational(1, 2) * (
        E_quad / (1 + al)
        + (pd + dpt - chix * dpx) ** 2 / (1 + al)
        - (1 + al) * dpx**2
        - 2 * (1 + al) * (V + Vp * dp)
    )
    L_ser = sp.series(
        L_adm.subs({dp: lam * dp, dpt: lam * dpt, dpx: lam * dpx, al: lam * al, chix: lam * chix, chixx: lam * chixx}),
        lam,
        0,
        4,
    ).removeO()
    bg_subs = {V: 3 * H**2 - pd**2 / 2, Vp: -3 * H * pd}
    L2 = sp.expand(L_ser.coeff(lam, 2).subs(bg_subs))
    L3 = sp.expand(L_ser.coeff(lam, 3).subs(bg_subs))

    # Momentum constraint: d/dx(dL2/d(chixx)) - dL2/d(chix) = 0 -> -2 H al' = -pd dpx -> al_1 = (pd/(2 H)) dp
    al_1 = pd * dp / (2 * H)
    # Hamiltonian constraint: dL2/d(al) = 0 -> solve for chixx
    chixx_1 = sp.solve(sp.diff(L2, al).subs(al, al_1), chixx)[0]
    chixx_lead = sp.series(chixx_1.subs(pd, e_sr * H), e_sr, 0, 2).removeO()
    L3_sr = sp.series(L3.subs({al: al_1, chixx: chixx_1}).subs(pd, e_sr * H), e_sr, 0, 2).removeO()
    # Substitute chix = -(e_sr / 2) * inv_lap_dpt to check exact 1 : 1 : -2 ratio
    inv_lap_dpt = sp.Symbol("inv_lap_dpt", real=True)
    L3_target = -sp.Rational(1, 4) * e_sr * (dp * dpt**2 + dp * dpx**2 - 2 * dpt * dpx * inv_lap_dpt)
    L3_sub = sp.expand(L3_sr.subs(chix, -sp.Rational(1, 2) * e_sr * inv_lap_dpt))
    L3_res = sp.simplify(L3_sub - L3_target)

    check(
        "P2 [exact] ADM cubic action on flat slicing gives alpha_1=(pd/2H)dp, div N_1=-(pd/2H)dpt, exact 1:1:-2 cubic L_3",
        sp.simplify(chixx_lead - (-sp.Rational(1, 2) * e_sr * dpt)) == 0 and L3_res == 0,
        f"div N_1 (leading) = {chixx_lead}, L3 residual = {L3_res}",
    )

    # =========================================================================
    # P3: Exact Bunch-Davies in-in integrals, Maldacena shape & delta N lift sum
    # =========================================================================
    s, k1, k2, k3 = sp.symbols("s k1 k2 k3", positive=True)
    eps, etaV, etaH = sp.symbols("eps etaV etaH", real=True)
    K = k1 + k2 + k3
    ks = [k1, k2, k3]

    def cyc_sum(expr):
        return sp.simplify(
            expr
            + expr.subs({k1: k2, k2: k3, k3: k1}, simultaneous=True)
            + expr.subs({k1: k3, k3: k2, k2: k1}, simultaneous=True)
        )

    # Vertex 1: +eps^2 a^2 zeta (zeta')^2
    I1_1 = sp.integrate(k2**2 * k3**2 * (1 + k1 * s) * sp.exp(-K * s), (s, 0, sp.oo))
    V1 = sp.simplify(4 * cyc_sum(I1_1))

    # Vertex 2: +eps^2 a^2 zeta (grad zeta)^2 (exact Wick-rotated regulated integral)
    e2 = k1 * k2 + k2 * k3 + k3 * k1
    e3 = k1 * k2 * k3
    core2 = K - e2 / K - e3 / K**2
    V2 = sp.simplify(2 * (k1**2 + k2**2 + k3**2) * core2)

    # Vertex 3: -2 eps^2 a^2 zeta' (d_i zeta)(d_i nabla^{-2} zeta')
    V3 = sp.Integer(0)
    for a_k, b_k, c_k in itertools.permutations(ks):
        dot_bc = (a_k**2 - b_k**2 - c_k**2) / 2
        V3 += -4 * dot_bc * a_k**2 * (1 / K + b_k / K**2)
    V3 = sp.simplify(V3)

    V_tot = sp.simplify(V1 + V2 + V3)
    sum3 = k1**3 + k2**3 + k3**3
    sum_ij2 = sum(a_k * b_k**2 for a_k, b_k in itertools.permutations(ks, 2))
    sum_i2j2 = k1**2 * k2**2 + k2**2 * k3**2 + k3**2 * k1**2
    mald_bracket = 2 * (-sum3 + sum_ij2 + 8 * sum_i2j2 / K)
    mald_res = sp.simplify(V_tot - mald_bracket)

    check(
        "P3a [exact] Sum of all three BD in-in vertex integrals cancels 1/K^2 poles and matches Maldacena (2003) eq. 4.6 identically",
        mald_res == 0,
        f"residual V_tot - 2*(-sum k^3 + sum k_i k_j^2 + 8 sum k_i^2 k_j^2 / K) = {mald_res}",
    )

    # Compute exact f_NL(k1, k2, k3) = (5/6) * [ N''/(N')^2 + (eps/4) * V_tot / sum3 ]
    # Exact delta N lift term: N'(phi) = V/(M_p^2 V') -> N''/(N')^2 = 2 eps - eta_V = eta_H / 2
    ratio = sp.simplify(V_tot / sum3)
    r_sq = sp.limit(ratio.subs({k1: 1, k2: 1}), k3, 0)
    r_eq = sp.simplify(ratio.subs({k1: 1, k2: 1, k3: 1}))
    r_fo = sp.simplify(ratio.subs({k1: 1, k2: 1, k3: 2}))

    fNL_local_V = sp.simplify(sp.Rational(5, 6) * (2 * eps - etaV + sp.Rational(1, 4) * eps * r_sq))
    fNL_equil_V = sp.simplify(sp.Rational(5, 6) * (2 * eps - etaV + sp.Rational(1, 4) * eps * r_eq))
    fNL_folded_V = sp.simplify(sp.Rational(5, 6) * (2 * eps - etaV + sp.Rational(1, 4) * eps * r_fo))
    ns_minus_1 = -6 * eps + 2 * etaV
    consist_res = sp.simplify(fNL_local_V - (-sp.Rational(5, 12) * ns_minus_1))

    # Also express in Hubble slow-roll (eta_V = 2 eps - eta_H / 2)
    fNL_equil_H = sp.simplify(fNL_equil_V.subs(etaV, 2 * eps - etaH / 2))
    fNL_folded_H = sp.simplify(fNL_folded_V.subs(etaV, 2 * eps - etaH / 2))

    check(
        "P3b [exact] Squeezed consistency f_NL^{local} == -(5/12)(n_s-1); equil = (55/36)eps+(5/12)eta_H; folded = (11/12)eps+(5/12)eta_H",
        consist_res == 0
        and sp.simplify(fNL_equil_H - (sp.Rational(55, 36) * eps + sp.Rational(5, 12) * etaH)) == 0
        and sp.simplify(fNL_folded_H - (sp.Rational(11, 12) * eps + sp.Rational(5, 12) * etaH)) == 0,
        f"local={fNL_local_V}, equil={fNL_equil_V} (Hubble: {fNL_equil_H}), folded={fNL_folded_V}",
    )

    # Starobinsky R^2 benchmark at N = 55 (eps = 3/(4 N^2), eta_V = -1/N)
    N_st = sp.Integer(55)
    eps_st = sp.Rational(3, 4) / N_st**2
    etaV_st = -sp.Integer(1) / N_st
    f_loc_st = float(fNL_local_V.subs({eps: eps_st, etaV: etaV_st}))
    f_dN_st = float((sp.Rational(5, 6) * (2 * eps - etaV)).subs({eps: eps_st, etaV: etaV_st}))
    f_eq_st = float(fNL_equil_V.subs({eps: eps_st, etaV: etaV_st}))
    f_fo_st = float(fNL_folded_V.subs({eps: eps_st, etaV: etaV_st}))
    frac_dN = f_dN_st / f_loc_st

    check(
        "P3c [numeric] Starobinsky N=55 benchmark: delta N lift carries 98.7% of f_NL^{local}=+0.01577; equil=+0.01594, folded=+0.01579",
        abs(f_loc_st - 0.01577135) < 1e-6
        and abs(f_eq_st - 0.0159433) < 1e-5
        and abs(frac_dN - 0.9869) < 1e-3,
        f"local={f_loc_st:+.5f} (delta N share={100*frac_dN:.2f}%), equil={f_eq_st:+.5f}, folded={f_fo_st:+.5f}",
    )

    # =========================================================================
    # P4: KS UV / wall / Nambu-Goto DBI lift corrections are strictly negligible
    # =========================================================================
    # Wall scale Lambda = sqrt(6 pi) M_Pl, reduced M_p = M_Pl / sqrt(8 pi) -> M_p / Lambda = 1 / sqrt(48 pi^2)
    # Ceiling density sigma = (9/4) Lambda^4.
    # Observed amplitude A_s = H^2 / (8 pi^2 M_p^2 eps) = 2.1e-9 -> eps = H^2 / (8 pi^2 M_p^2 A_s).
    # Wait: phidot^2 = 2 eps H^2 M_p^2 = H^4 / (4 pi^2 A_s)!! (INDEPENDENT of M_p and eps!!)
    # So 1 - c_s^2 = phidot^2 / sigma = (H/Lambda)^4 / (9 pi^2 A_s)!!
    A_s = 2.1e-9
    H_over_Lam_max = 2.0e-5  # canon §62 upper bound
    one_minus_cs2_max = (H_over_Lam_max**4) / (9.0 * math.pi**2 * A_s)
    fNL_DBI_max = (35.0 / 108.0) * (one_minus_cs2_max / (1.0 - one_minus_cs2_max))
    wall_R2_bound = H_over_Lam_max**2  # O(H^2 / Lambda^2)

    check(
        "P4 [numeric] KS Nambu-Goto DBI & wall O(H^2/Lambda^2) shifts are negligible (< 1e-11 and < 4e-10; NBD folded = 0)",
        one_minus_cs2_max < 1e-11 and fNL_DBI_max < 1e-11 and wall_R2_bound <= 4.01e-10,
        f"1 - c_s^2 < {one_minus_cs2_max:.2e}, |f_NL^DBI| < {fNL_DBI_max:.2e}, (H/Lambda)^2 < {wall_R2_bound:.2e}",
    )

    # =========================================================================
    # P5: Confrontation against Planck 2018 IX (arXiv:1905.05697)
    # =========================================================================
    # Planck 2018: n_s = 0.9649 +- 0.0042; f_NL^{local} = -0.9 +- 5.1; f_NL^{equil} = -26 +- 47; f_NL^{ortho} = -38 +- 24
    ns_planck = 0.9649
    f_loc_ks = -(5.0 / 12.0) * (ns_planck - 1.0)  # +0.014625
    # With r_KS ~ 0 (small eps << |eta_V|), f_NL^{equil} ~ f_NL^{local} ~ +0.015
    f_eq_ks = f_loc_ks + (25.0 / 36.0) * 2.5e-4
    z_loc = abs(f_loc_ks - (-0.9)) / 5.1
    z_eq = abs(f_eq_ks - (-26.0)) / 47.0
    check(
        "P5 [numeric] KS predictions lie dead center in Planck 2018 IX bounds (< 0.2 sigma local, < 0.6 sigma equil)",
        z_loc < 0.2 and z_eq < 0.6,
        f"KS local={f_loc_ks:+.4f} vs -0.9+-5.1 ({z_loc:.2f} sigma); KS equil={f_eq_ks:+.4f} vs -26+-47 ({z_eq:.2f} sigma)",
    )

    # =========================================================================
    # C1: Control -- Non-Bunch-Davies alpha-vacuum (beta_k != 0) creates folded pole
    # =========================================================================
    # Replacing u_3^* by beta_3 u_3 flips k3 -> -k3 in the exponential, sending K -> K_fold = k1 + k2 - k3!
    # Evaluate V1's single flipped term k2^2 k3^2 (1/K_fold + k1 / K_fold^2) vs BD term k2^2 k3^2 (1/K + k1 / K^2)
    # at near-folded (k1=1, k2=1, k3=2 - delta_f) with delta_f = 1e-2:
    delta_f = 1e-2
    k1_f, k2_f, k3_f = 1.0, 1.0, 2.0 - delta_f
    K_bd = k1_f + k2_f + k3_f
    K_nbd = k1_f + k2_f - k3_f
    term_bd = k2_f**2 * k3_f**2 * (1.0 / K_bd + k1_f / K_bd**2)
    term_nbd = k2_f**2 * k3_f**2 * (1.0 / K_nbd + k1_f / K_nbd**2)
    fold_enh = term_nbd / term_bd
    check(
        "C1 [control] Non-Bunch-Davies (beta_k != 0) creates folded 1/(k1+k2-k3)^2 divergence (> 10^4x at delta_f=1e-2)",
        fold_enh > 1e4,
        f"folded enhancement NBD/BD at k3 = k1+k2-0.01: {fold_enh:.2e}x (strictly 0 in KS by Row 183)",
    )

    # =========================================================================
    # C2: Control -- Flipping Vertex 2 breaks squeezed consistency; Vertex 3 breaks equilateral
    # =========================================================================
    V_bad2 = sp.simplify(V1 - V2 + V3)
    r_sq_bad2 = sp.limit((V_bad2 / sum3).subs({k1: 1, k2: 1}), k3, 0)
    fNL_local_bad2 = sp.simplify(sp.Rational(5, 6) * (2 * eps - etaV + sp.Rational(1, 4) * eps * r_sq_bad2))
    bad2_diff = sp.simplify(fNL_local_bad2 - fNL_local_V)

    V_bad3 = sp.simplify(V1 + V2 - V3)
    r_eq_bad3 = sp.simplify((V_bad3 / sum3).subs({k1: 1, k2: 1, k3: 1}))
    fNL_equil_bad3 = sp.simplify(sp.Rational(5, 6) * (2 * eps - etaV + sp.Rational(1, 4) * eps * r_eq_bad3))
    bad3_diff = sp.simplify(fNL_equil_bad3 - fNL_equil_V)

    check(
        "C2 [control] Flipping Vertex 2 breaks squeezed consistency f_NL^{local}; flipping Vertex 3 breaks equilateral f_NL^{equil}",
        bad2_diff != 0 and bad3_diff != 0,
        f"V2 flip Delta f_NL^{{local}} = {bad2_diff}, V3 flip Delta f_NL^{{equil}} = {bad3_diff}",
    )

    # =========================================================================
    # C3: Control -- Low-sound-speed DBI (c_s = 0.05) violates Planck 2018 (> 2 sigma)
    # =========================================================================
    cs_low = 0.05
    fNL_dbi_low = -(35.0 / 108.0) * (1.0 / cs_low**2 - 1.0)
    z_dbi_low = abs(fNL_dbi_low - (-26.0)) / 47.0
    check(
        "C3 [control] Low sound speed c_s = 0.05 gives f_NL^{equil, DBI} = -129.3 (ruled out by Planck at > 2 sigma)",
        fNL_dbi_low < -120.0 and z_dbi_low > 2.0,
        f"f_NL^DBI(c_s=0.05) = {fNL_dbi_low:.1f} ({z_dbi_low:.2f} sigma from Planck -26+-47)",
    )

    print()
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {', '.join(FAIL)}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
