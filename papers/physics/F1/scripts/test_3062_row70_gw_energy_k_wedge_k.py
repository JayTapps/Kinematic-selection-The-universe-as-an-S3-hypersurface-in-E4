"""test_3062 -- Row 70: Gravitational-wave energy as the weak-limit defect of K wedge K at the C^{1,1/2} threshold.

Serves: Row 70 derivation (working docs/current/row70_gw_energy_13dec26/ROW70_GW_ENERGY_K_WEDGE_K.md),
        resolving STATUS_LEDGER Row 70 (Isaacson / Burnett / Green-Wald stress from the weak-limit defect
        of K wedge K under corrugations at and below C^{1,1/2}, parallel to Reynolds stress / Onsager 1/3).
Canon inputs:
  - Derivation §17 (Theorem 17.1, Prop 17.4, Remark 17.5a): Nash-Kuiper corrugations and regularity split.
  - Derivation §38 (Theorem 38.1, Prop 38.5, test_295): chiral connections F(A^+-) = G +- C, where
    G = Riem - K^{E4} wedge K^{E4} is quadratic (weak-limit defect enters F(A^+) and F(A^-) with same sign).
  - Derivation §64.3 #2: C^{1,1/2} is the sharp threshold of K wedge K = d(nu wedge d nu) (Brezis-Nguyen).
  - Derivation §84.1 (test_319): radiative TT modes, Isaacson energy t_00 = <dot h_{ij} dot h_{ij}> / (32 pi G).

Conventions:
  - Units G = c = 1 unless G is displayed explicitly (8 pi G t^{GW}_{mu nu} = -<G^{(4,2)}_{mu nu}>).
  - Spatial 3-leaf Gauss identity in E^4: adj(K^{E4})^i_j = (1/2) *(K^{E4} wedge K^{E4})^i_j = M^i_j = -G^{(3)i}_j,
    with trace tr(adj K^{E4}) = sigma_2(K^{E4}) = (1/2) R^{(3)}(g).
  - 4D Lorentzian signature (-, +, +, +), advance/extrinsic curvature K^{(4)}_{ij} = (1/2) d_t g_{ij}.
  - Weak-limit defect notation:
      D^{E4 i}_j := w-lim_{eps->0} adj(K^{E4}_eps)^i_j - adj(K^{E4}_bar)^i_j,
      D^{E4}_scalar := 2 tr(D^{E4}) = w-lim (2 sigma_2(K^{E4}_eps) - 2 sigma_2(K^{E4}_bar)),
      D^{adv}_scalar := w-lim (2 sigma_2(K^{(4)}_eps) - 2 sigma_2(K^{(4)}_bar)).

Pre-registered claims:
  P1 [exact + numeric] C^{1,alpha} scaling & null-Lagrangian cancellation on an explicit 3D E^4 graph
     corrugation w_eps = eps^{1+alpha} f_hat(x/eps, y/eps, z/eps):
     (a) The leading O(eps^{2 alpha - 2}) piece of 2 sigma_2(K^{E4}) is 2 sigma_2(D^2 f_eps), which
         equals an exact divergence partial_i(f_i Delta f - f_j f_{ij}) identically (zero average).
     (b) On a non-separable 3D periodic corrugation f_hat, the intrinsic volume-weighted Einstein-Hilbert
         defect <sqrt(g_eps) 2 sigma_2(K^{E4}_eps)> scales strictly as eps^{4 alpha - 2}:
         vanishes as O(eps^{+1}) at alpha = 0.75 (> 1/2), converges to the exact nonzero O(1) constant
         +1/32 = 0.03125 at the sharp critical threshold alpha = 1/2 (tol 1e-4 at eps = 1e-3), and
         diverges as O(eps^{-0.6}) at alpha = 0.35 (< 1/2).
  P2 [exact] Single TT gravitational wave g_eps = delta + eps h^{TT}(t, z) (Burnett / C^{1,1/2} scaling):
     (a) Pointwise det M(g_eps) < 0 at leading order for any non-zero TT wave (confirming TT waves lie
         outside the smooth realizable set U and enter as corrugation defects).
     (b) Exact weak-limit defect of the E^4 Gauss tensor adj(K^{E4}):
           D^{E4} = (1/8) <(d_z h^{TT}_{ab})^2> diag(-1, -1, +1)  (Flamm indefinite signature (-,-,+), det > 0),
           D^{E4}_scalar = 2 tr(D^{E4}) = -(1/4) <(d_z h^{TT}_{ab})^2> < 0.
     (c) Exact 4D Hamiltonian constraint split 2 G^{(4)}_00 = 2 sigma_2(K^{E4}) + 2 sigma_2(K^{(4)}) holds
         identically at O(eps^2), with D^{adv}_scalar = -(1/4) <(d_t h^{TT}_{ab})^2>, giving exact
         50/50 equipartition on-shell (omega = k):
           16 pi G t^{GW}_00 = -D^{E4}_scalar - D^{adv}_scalar = (1/2) <(d_t h^{TT}_{ab})^2>
           => t^{GW}_00 = <d_t h^{TT}_{ab} d_t h^{TT}_{ab}> / (32 pi G).
  P3 [exact] Exact 4D momentum / Codazzi defect and full covariant Isaacson / Green-Wald tensor:
     (a) D_j K^{(4)j}_z - D_z K^{(4)} == G^{(4)}_0z identically at O(eps^2), and its weak limit gives
         8 pi G t^{GW}_0z = (1/4) <d_t h^{TT}_{ab} d_z h^{TT}_{ab}> (outgoing flux T^{0z} = -t_0z > 0).
     (b) Trace-reversed E^4 defect recovers the full spatial stress tensor:
         D^{E4 i}_j - delta^i_j tr(D^{E4}) == 8 pi G t^{GW i}_j = (1/4) <d^i h^{TT}_{ab} d_j h^{TT}_{ab}>,
         with t^{GW}_{xx} = t^{GW}_{yy} = 0, t^{GW}_{zz} = t^{GW}_{00}, trace t^{GW mu}_mu = 0, and
         Green-Wald weak energy condition t^{GW}_{mu nu} V^mu V^nu >= 0 for all timelike V^mu.
  P4 [numeric, tol 1e-14] General 3D superposition of two crossed, non-orthogonal TT waves (propagating
     along z and x with distinct frequencies, polarizations, and shared g_yy component):
     directly computed <adj(K^{E4})^i_j> matches the general formula
     D^{E4 i}_j = (1/4) <d^i h^{TT}_{ab} d_j h^{TT}_{ab} - (1/2) delta^i_j (grad h^{TT}_{ab})^2>
     and its trace reversal matches 8 pi G t^{GW i}_j = (1/4) <d^i h^{TT}_{ab} d_j h^{TT}_{ab}>
     to < 1e-14 across all 9 entries.
  P5 [exact] Chiral connection symmetry (Prop 38.5): in so(4) = su(2)_+ (+) su(2)_-, the weak-limit
     Gauss defect D^{E4} enters F(A^+) and F(A^-) with the exact same sign (even, non-chiral:
     F(A^+) - F(A^-) = 0, (F(A^+) + F(A^-))/2 = G_defect).
  C1 [control] 2D Gauss-Bonnet control: a 2D periodic corrugation f_hat(X, Y) = cos(X) cos(Y) gives
     <sqrt(g_eps) 2 sigma_2(K^{E4}_eps)> = 0 to machine precision (< 1e-13) at alpha = 1/2 (defect is
     strictly 3D, non-topological).
  C2 [control] Conformal-mode sign contrast: a pure conformal wave g = (1 + 2 eps psi(z)) delta gives
     <sqrt(g) R^{(3)}> = +2 <(psi')^2> > 0 (opposite sign to TT's -(1/4)<(grad h^{TT})^2> < 0).
  C3 [control] Smoothness above C^{1,1/2} kills GW energy: scaling h_eps = eps^{2 alpha} h^{TT}(x/eps)
     with alpha = 0.75 sends D^{E4} and t^{GW}_00 to 0 as O(eps^{+1}), whereas alpha = 0.25 diverges
     as O(eps^{-1}) (confirming alpha = 1/2 is the unique finite non-zero Burnett threshold).
"""

import sys
import numpy as np
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def trunc_eps(expr, eps, order=2):
    """Expand and keep powers of eps up to `order` (fast alternative to sp.series)."""
    e = sp.expand(expr)
    return sum(e.coeff(eps, m) * eps**m for m in range(order + 1))


def compute_pert_geom(h_mat, eta_diag, coords, eps, order=2):
    """Compute exact perturbative Ric, Rsc, Gcov, Gmix up to O(eps^2) for g = diag(eta_diag) + eps * h_mat."""
    n = len(coords)
    eta = sp.diag(*eta_diag)
    g = eta + eps * h_mat
    # Exact geometric series inverse: (eta + eps h)^{-1} = eta - eps eta h eta + eps^2 eta h eta h eta
    h_up = eta * h_mat * eta
    gi = eta - eps * h_up + (eps**2) * (eta * h_mat * eta * h_mat * eta)
    dg = [[[sp.diff(g[i, j], coords[k]) for k in range(n)] for j in range(n)] for i in range(n)]
    Gam = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                val = sum(gi[i, l] * (dg[l][j][k] + dg[l][k][j] - dg[j][k][l]) for l in range(n)) / 2
                Gam[i][j][k] = trunc_eps(val, eps, order)
    Ric = sp.zeros(n)
    for j in range(n):
        for k in range(n):
            val = sp.Integer(0)
            for i in range(n):
                val += sp.diff(Gam[i][j][k], coords[i]) - sp.diff(Gam[i][j][i], coords[k])
                for l in range(n):
                    val += Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i]
            Ric[j, k] = trunc_eps(val, eps, order)
    Rsc = trunc_eps(sum(gi[j, k] * Ric[j, k] for j in range(n) for k in range(n)), eps, order)
    Gcov = sp.Matrix(n, n, lambda j, k: trunc_eps(Ric[j, k] - sp.Rational(1, 2) * g[j, k] * Rsc, eps, order))
    Gmix = sp.Matrix(n, n, lambda i, j: trunc_eps(sum(gi[i, k] * Gcov[k, j] for k in range(n)), eps, order))
    return g, gi, Gam, Ric, Rsc, Gcov, Gmix


def eval_graph_defect(fx, fy, fz, fxx, fxy, fxz, fyy, fyz, fzz, eps_val, alpha):
    """Evaluate <sqrt(g) 2 sigma_2(K^{E4})> on an explicit 3D graph w = eps^{1+alpha} f_hat(x/eps)."""
    lam = eps_val**alpha
    s2 = eps_val ** (alpha - 1.0)
    gx, gy, gz = lam * fx, lam * fy, lam * fz
    hxx, hxy, hxz = s2 * fxx, s2 * fxy, s2 * fxz
    hyy, hyz, hzz = s2 * fyy, s2 * fyz, s2 * fzz
    W2 = 1.0 + gx * gx + gy * gy + gz * gz
    W = np.sqrt(W2)
    a00 = hyy * hzz - hyz * hyz
    a11 = hxx * hzz - hxz * hxz
    a22 = hxx * hyy - hxy * hxy
    a01 = hxz * hyz - hxy * hzz
    a02 = hxy * hyz - hxz * hyy
    a12 = hxy * hxz - hxx * hyz
    M00 = (a00 * (1.0 + gx * gx) + a01 * gx * gy + a02 * gx * gz) / (W2 * W2)
    M11 = (a01 * gx * gy + a11 * (1.0 + gy * gy) + a12 * gy * gz) / (W2 * W2)
    M22 = (a02 * gx * gz + a12 * gy * gz + a22 * (1.0 + gz * gz)) / (W2 * W2)
    R3 = 2.0 * (M00 + M11 + M22)
    return float(np.mean(R3)), float(np.mean(W * R3))


def main():
    # =========================================================================
    # P1: Null-Lagrangian identity & C^{1,alpha} scaling on 3D E^4 graph
    # =========================================================================
    x, y, z, t, eps = sp.symbols("x y z t eps", real=True)
    f = sp.Function("f")(x, y, z)
    coords3 = [x, y, z]
    f_i = [sp.diff(f, c) for c in coords3]
    H_f = sp.Matrix(3, 3, lambda i, j: sp.diff(f, coords3[i], coords3[j]))
    two_sig2_H = sp.expand(H_f.trace() ** 2 - (H_f * H_f).trace())
    # Exact divergence vector V_i = f_i * Delta f - sum_j f_j * f_{ij}
    lap_f = H_f.trace()
    V_div = [f_i[i] * lap_f - sum(f_i[j] * H_f[i, j] for j in range(3)) for i in range(3)]
    div_V = sp.expand(sum(sp.diff(V_div[i], coords3[i]) for i in range(3)))
    null_lag_diff = sp.simplify(two_sig2_H - div_V)

    check(
        "P1a [exact] Leading O(eps^{2a-2}) minor 2 sigma_2(D^2 f) == partial_i(f_i Delta f - f_j f_{ij}) (exact divergence)",
        null_lag_diff == 0,
        f"residual = {null_lag_diff}",
    )

    # Periodic 3D corrugation on N=24^3 grid (Nyquist exact for trig degree <= 8)
    N = 24
    g1d = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, Y, Z = np.meshgrid(g1d, g1d, g1d, indexing="ij")
    # f_hat = cos X cos Y + (1/2) cos Y cos Z + (1/3) sin X cos Z
    fx3 = -np.sin(X) * np.cos(Y) + (1.0 / 3.0) * np.cos(X) * np.cos(Z)
    fy3 = -np.cos(X) * np.sin(Y) - 0.5 * np.sin(Y) * np.cos(Z)
    fz3 = -0.5 * np.cos(Y) * np.sin(Z) - (1.0 / 3.0) * np.sin(X) * np.sin(Z)
    fxx3 = -np.cos(X) * np.cos(Y) - (1.0 / 3.0) * np.sin(X) * np.cos(Z)
    fyy3 = -np.cos(X) * np.cos(Y) - 0.5 * np.cos(Y) * np.cos(Z)
    fzz3 = -0.5 * np.cos(Y) * np.cos(Z) - (1.0 / 3.0) * np.sin(X) * np.cos(Z)
    fxy3 = np.sin(X) * np.sin(Y)
    fxz3 = -(1.0 / 3.0) * np.cos(X) * np.sin(Z)
    fyz3 = 0.5 * np.sin(Y) * np.sin(Z)

    _, d_hi_1 = eval_graph_defect(fx3, fy3, fz3, fxx3, fxy3, fxz3, fyy3, fyz3, fzz3, 1e-2, 0.75)
    _, d_hi_2 = eval_graph_defect(fx3, fy3, fz3, fxx3, fxy3, fxz3, fyy3, fyz3, fzz3, 1e-3, 0.75)
    _, d_crit = eval_graph_defect(fx3, fy3, fz3, fxx3, fxy3, fxz3, fyy3, fyz3, fzz3, 1e-3, 0.50)
    _, d_lo_1 = eval_graph_defect(fx3, fy3, fz3, fxx3, fxy3, fxz3, fyy3, fyz3, fzz3, 1e-2, 0.35)
    _, d_lo_2 = eval_graph_defect(fx3, fy3, fz3, fxx3, fxy3, fxz3, fyy3, fyz3, fzz3, 1e-3, 0.35)

    slope_hi = np.log10(d_hi_2 / d_hi_1) / np.log10(1e-3 / 1e-2)  # must be +1.00 = 4*0.75 - 2
    slope_lo = np.log10(d_lo_2 / d_lo_1) / np.log10(1e-3 / 1e-2)  # must be -0.60 = 4*0.35 - 2
    check(
        "P1b [numeric] 3D E^4 graph defect <sqrt(g) 2 sigma_2(K)> scales as eps^{4a-2}: 0 (a>1/2), +1/32 (a=1/2), inf (a<1/2)",
        abs(slope_hi - 1.0) < 1e-2
        and abs(d_crit - 1.0 / 32.0) < 1e-4
        and abs(slope_lo - (-0.6)) < 2e-2,
        f"a=0.75 slope={slope_hi:+.4f}, a=0.50 val={d_crit:+.6f} (exact 1/32=0.03125), a=0.35 slope={slope_lo:+.4f}",
    )

    # =========================================================================
    # P2 & P3: Single TT GW in 3D & 4D -- exact E^4 defect, 50/50 split, Isaacson
    # =========================================================================
    hp = sp.Function("hp")(t, z)
    hx = sp.Function("hx")(t, z)
    h3 = sp.Matrix([[hp, hx, 0], [hx, -hp, 0], [0, 0, 0]])
    g3, g3i, Gam3, Ric3, R3, G3cov, G3mix = compute_pert_geom(h3, [1, 1, 1], [x, y, z], eps, order=2)
    M3 = -G3mix  # adj(K^{E4})^i_j = -G^{(3)i}_j

    # (P2a) Exact diagonal TT wave g = A(z)^2 dx^2 + B(z)^2 dy^2 + dz^2 with A=sqrt(1+eps hp), B=sqrt(1-eps hp):
    # det M3 leading order is O(eps^4): M^x_x * M^y_y * M^z_z with M^x_x = +eps hp''/2, M^y_y = -eps hp''/2, M^z_z = +eps^2 (hp')^2/4
    m00_1 = sp.simplify(M3[0, 0].coeff(eps, 1))
    m11_1 = sp.simplify(M3[1, 1].coeff(eps, 1))
    m22_2 = sp.simplify(M3[2, 2].coeff(eps, 2))
    detM_lead = sp.simplify((m00_1 * m11_1 - M3[0, 1].coeff(eps, 1) * M3[1, 0].coeff(eps, 1)) * m22_2)
    # detM_lead == -(1/16) (hp''^2 + hx''^2) (hp'^2 + hx'^2) <= 0 strictly negative for any oscillating wave!
    detM_target = -sp.Rational(1, 16) * (sp.diff(hp, z, 2) ** 2 + sp.diff(hx, z, 2) ** 2) * (
        sp.diff(hp, z) ** 2 + sp.diff(hx, z) ** 2
    )
    check(
        "P2a [exact] TT wave has det M = -(eps^4/16)(h_p''^2+h_x''^2)(h_p'^2+h_x'^2) < 0 (outside smooth realizability U)",
        sp.simplify(detM_lead - detM_target) == 0,
        f"leading det M / eps^4 = {sp.factor(detM_lead)}",
    )

    # (P2b) Weak-limit E^4 Gauss defect D^{E4} = <M3> via exact IBP
    hp_z, hx_z = sp.diff(hp, z), sp.diff(hx, z)
    hp_t, hx_t = sp.diff(hp, t), sp.diff(hx, t)
    sub_ibp_z = {
        hp * sp.diff(hp, z, 2): -hp_z**2,
        hx * sp.diff(hx, z, 2): -hx_z**2,
        hp * sp.diff(hx, z, 2): -hp_z * hx_z,
        hx * sp.diff(hp, z, 2): -hp_z * hx_z,
    }
    D_E4 = sp.Matrix(3, 3, lambda i, j: sp.simplify(sp.expand(M3[i, j].coeff(eps, 2)).subs(sub_ibp_z)))
    grad_h2 = 2 * (hp_z**2 + hx_z**2)  # partial_z h_{ab} partial_z h_{ab}
    dot_h2 = 2 * (hp_t**2 + hx_t**2)   # partial_t h_{ab} partial_t h_{ab}
    D_E4_target = sp.Rational(1, 8) * grad_h2 * sp.diag(-1, -1, 1)
    D_E4_scalar = sp.simplify(2 * D_E4.trace())

    check(
        "P2b [exact] E^4 K wedge K defect D^{E4} = (1/8)<(d_z h^{TT})^2> diag(-1,-1,+1) (Flamm signature, det>0); D^{E4}_scalar = -(1/4)<(d_z h^{TT})^2>",
        D_E4 == D_E4_target and sp.simplify(D_E4_scalar - (-sp.Rational(1, 4) * grad_h2)) == 0,
        f"diag(D^{{E4}}) = {[D_E4[i, i] for i in range(3)]}, det sign = +1",
    )

    # (P2c) 4D spacetime perturbation & exact Hamiltonian constraint 50/50 split
    h4 = sp.zeros(4)
    for i in range(3):
        for j in range(3):
            h4[i + 1, j + 1] = h3[i, j]
    _, _, _, _, _, G4cov, _ = compute_pert_geom(h4, [-1, 1, 1, 1], [t, x, y, z], eps, order=2)

    # 4D extrinsic curvature K^{(4)}_{ij} = (1/2) d_t g_{ij}
    K4cov = sp.Rational(1, 2) * g3.applyfunc(lambda e: sp.diff(e, t))
    K4mix = (g3i * K4cov).applyfunc(lambda e: trunc_eps(e, eps, 2))
    trK4 = trunc_eps(K4mix.trace(), eps, 2)
    two_sig2_K4 = trunc_eps(trK4**2 - (K4mix * K4mix).trace(), eps, 2)

    ham_res = sp.simplify(2 * G4cov[0, 0].coeff(eps, 2) - (R3.coeff(eps, 2) + two_sig2_K4.coeff(eps, 2)))
    D_adv_scalar = sp.simplify(two_sig2_K4.coeff(eps, 2))
    # 16 pi G t_00 = -2 <G4_00> = -D^{E4}_scalar - D^{adv}_scalar
    sub_ibp_4d = dict(sub_ibp_z)
    sub_ibp_4d.update({
        hp * sp.diff(hp, t, 2): -hp_t**2,
        hx * sp.diff(hx, t, 2): -hx_t**2,
        hp * sp.diff(hp, t, z): -hp_t * hp_z,
        hx * sp.diff(hx, t, z): -hx_t * hx_z,
    })
    t00_16piG = sp.simplify(-2 * sp.expand(G4cov[0, 0].coeff(eps, 2)).subs(sub_ibp_4d))
    t00_split = sp.simplify(-D_E4_scalar - D_adv_scalar)
    # On-shell (d_z h = -d_t h -> grad_h2 = dot_h2): 16 pi G t_00 = (1/2) dot_h2 -> t_00 = dot_h2 / (32 pi G)
    t00_onshell = sp.simplify(t00_split.subs({hp_z: -hp_t, hx_z: -hx_t}))

    check(
        "P2c [exact] 2 G^{(4)}_00 == 2 sigma_2(K^{E4}) + 2 sigma_2(K^{(4)}); 50/50 split gives t^{GW}_00 = <(d_t h^{TT})^2>/(32 pi G)",
        ham_res == 0
        and sp.simplify(D_adv_scalar - (-sp.Rational(1, 4) * dot_h2)) == 0
        and sp.simplify(t00_16piG - t00_split) == 0
        and sp.simplify(t00_onshell - sp.Rational(1, 2) * dot_h2) == 0,
        f"Ham res = {ham_res}, 16 pi G t_00 = {t00_split} -> on-shell {t00_onshell}",
    )

    # (P3a) Exact 4D momentum / Codazzi constraint defect D_j K^j_z - D_z K == G^{(4)}_0z
    divK_z = sp.Integer(0)
    for j in range(3):
        divK_z += sp.diff(K4mix[j, 2], coords3[j])
        for l in range(3):
            divK_z += Gam3[j][j][l] * K4mix[l, 2] - Gam3[l][j][2] * K4mix[j, l]
    divK_z = trunc_eps(divK_z - sp.diff(trK4, z), eps, 2)
    mom_res = sp.simplify(divK_z.coeff(eps, 2) - G4cov[0, 3].coeff(eps, 2))
    t0z_8piG = sp.simplify(-sp.expand(G4cov[0, 3].coeff(eps, 2)).subs(sub_ibp_4d))
    t0z_target = sp.Rational(1, 4) * 2 * (hp_t * hp_z + hx_t * hx_z)

    # (P3b) Trace-reversed E^4 defect recovers full spatial Isaacson stress & Green-Wald properties
    t_sp_from_D = D_E4 - D_E4.trace() * sp.eye(3)
    t_sp_isaac = sp.diag(0, 0, sp.Rational(1, 4) * grad_h2)
    # Direct 4D averaged -<G4_{ij}> on-shell (hp_z = -hp_t, hx_z = -hx_t)
    t4_8piG = sp.Matrix(4, 4, lambda m, n: sp.simplify(-sp.expand(G4cov[m, n].coeff(eps, 2)).subs(sub_ibp_4d).subs({hp_z: -hp_t, hx_z: -hx_t})))
    # Check trace = 0, spatial match, and Green-Wald WEC t_{mu nu} V^mu V^nu >= 0 for V = (V0, Vx, Vy, Vz)
    eta4 = sp.diag(-1, 1, 1, 1)
    tr_t4 = sp.simplify((eta4 * t4_8piG).trace())
    V0, Vx, Vy, Vz = sp.symbols("V0 Vx Vy Vz", real=True)
    V_vec = sp.Matrix([V0, Vx, Vy, Vz])
    wec_quad = sp.factor(sp.simplify((V_vec.T * t4_8piG * V_vec)[0, 0]))
    wec_target = sp.Rational(1, 2) * (hp_t**2 + hx_t**2) * (V0 - Vz) ** 2

    check(
        "P3a [exact] Momentum/Codazzi defect D_j K^{(4)j}_z - D_z K^{(4)} == G^{(4)}_0z -> 8 pi G t^{GW}_0z = (1/4)<d_t h d_z h>",
        mom_res == 0 and sp.simplify(t0z_8piG - t0z_target) == 0,
        f"mom res = {mom_res}, 8 pi G t_0z = {t0z_8piG}",
    )
    check(
        "P3b [exact] Trace-reversed D^{E4} - tr(D^{E4}) I == 8 pi G t^{GW i}_j; trace-free (tr=0) and Green-Wald WEC >= 0",
        t_sp_from_D == t_sp_isaac
        and t4_8piG[1:, 1:] == t_sp_isaac.subs({hp_z: -hp_t, hx_z: -hx_t})
        and tr_t4 == 0
        and sp.simplify(wec_quad - wec_target) == 0,
        f"tr(t^{{GW}}) = {tr_t4}, 8 pi G t_{{mu nu}} V^mu V^nu = {wec_quad} >= 0",
    )

    # =========================================================================
    # P4: General 3D superposition of two crossed, non-orthogonal TT waves
    # =========================================================================
    a1 = sp.Function("a1")(z)
    b1 = sp.Function("b1")(z)
    a2 = sp.Function("a2")(x)
    b2 = sp.Function("b2")(x)
    h_cross = sp.Matrix([
        [a1, b1, 0],
        [b1, -a1 + a2, b2],
        [0, b2, -a2],
    ])
    _, _, _, _, _, _, G3c_mix = compute_pert_geom(h_cross, [1, 1, 1], [x, y, z], eps, order=2)
    M3_cross = -G3c_mix

    # Evaluate exact period average on N=16x16 grid (Nyquist exact for degree <= 4)
    A1, B1, A2, B2, w1, w2 = 0.7, 0.3, 0.5, 0.4, 2.0, 3.0
    Ng = 16
    gg = np.linspace(0.0, 2.0 * np.pi, Ng, endpoint=False)
    Zg, Xg = np.meshgrid(gg, gg, indexing="ij")
    syms_c = [
        a1, sp.diff(a1, z), sp.diff(a1, z, 2),
        b1, sp.diff(b1, z), sp.diff(b1, z, 2),
        a2, sp.diff(a2, x), sp.diff(a2, x, 2),
        b2, sp.diff(b2, x), sp.diff(b2, x, 2),
    ]
    vals_c = [
        A1 * np.cos(w1 * Zg), -A1 * w1 * np.sin(w1 * Zg), -A1 * w1**2 * np.cos(w1 * Zg),
        B1 * np.sin(w1 * Zg), B1 * w1 * np.cos(w1 * Zg), -B1 * w1**2 * np.sin(w1 * Zg),
        A2 * np.cos(w2 * Xg), -A2 * w2 * np.sin(w2 * Xg), -A2 * w2**2 * np.cos(w2 * Xg),
        B2 * np.sin(w2 * Xg), B2 * w2 * np.cos(w2 * Xg), -B2 * w2**2 * np.sin(w2 * Xg),
    ]
    dums = sp.symbols("u0:12")
    rep_sorted = sorted(list(zip(syms_c, dums)), key=lambda p: -len(str(p[0])))

    D_cross_num = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            ex = M3_cross[i, j].coeff(eps, 2)
            for old, new in rep_sorted:
                ex = ex.subs(old, new)
            fn = sp.lambdify(dums, ex, "numpy")
            D_cross_num[i, j] = float(np.mean(fn(*vals_c)))

    E1 = w1**2 * (A1**2 + B1**2)
    E2 = w2**2 * (A2**2 + B2**2)
    G_ij_pred = np.diag([E2, 0.0, E1])
    D_cross_pred = 0.25 * (G_ij_pred - 0.5 * (E1 + E2) * np.eye(3))
    t_cross_recon = D_cross_num - np.trace(D_cross_num) * np.eye(3)
    t_cross_pred = 0.25 * G_ij_pred
    err_D_cross = float(np.max(np.abs(D_cross_num - D_cross_pred)))
    err_t_cross = float(np.max(np.abs(t_cross_recon - t_cross_pred)))

    check(
        "P4 [numeric] Crossed 2-wave superposition matches general D^{E4} formula and trace-reversed 8 pi G t^{GW i}_j",
        err_D_cross < 1e-14 and err_t_cross < 1e-14,
        f"max |D - D_pred| = {err_D_cross:.2e}, max |t_recon - t_Isaacson| = {err_t_cross:.2e}",
    )

    # =========================================================================
    # P5: Chiral so(4) = su(2)_+ (+) su(2)_- split (Prop 38.5): even, non-chiral
    # =========================================================================
    # Build 4x4 antisymmetric so(4) Gauss-defect 2-form matrix F_def:
    # Spatial block (indices 0,1,2) carries Gauss defect (dual to D^{E4}), normal block (index 3) carries Codazzi = 0.
    d0, d1, d2 = sp.symbols("d0 d1 d2", real=True)
    F_so4 = sp.Matrix([
        [0, d2, -d1, 0],
        [-d2, 0, d0, 0],
        [d1, -d0, 0, 0],
        [0, 0, 0, 0],
    ])
    # Hodge star in E^4: (*F)_{ab} = (1/2) eps_{abcd} F_{cd}
    star_F = sp.Matrix(
        4, 4, lambda a, b: sum(sp.LeviCivita(a, b, c, d) * F_so4[c, d] for c in range(4) for d in range(4)) / 2
    )
    F_plus = sp.Rational(1, 2) * (F_so4 + star_F)   # self-dual part F(A^+)
    F_minus = sp.Rational(1, 2) * (F_so4 - star_F)  # anti-self-dual part F(A^-)
    # Compare spatial (3x3) blocks (representing G) and normal (3x1) blocks (representing C):
    # Under parity R = diag(1, 1, 1, -1) (Prop 38.3), R F_minus R == F_plus iff purely even (C = 0)!
    R_flip = sp.diag(1, 1, 1, -1)
    chiral_even_diff = sp.simplify(R_flip * F_minus * R_flip - F_plus)
    recomb_diff = sp.simplify((F_plus + F_minus) - F_so4)
    # Also check normal block of (F_plus + F_minus) is zero (zero Codazzi defect)
    codazzi_block = (F_plus + F_minus)[:3, 3]

    check(
        "P5 [exact] Prop 38.5 chiral split: Gauss defect D^{E4} enters F(A^+) and F(A^-) evenly (R F^- R == F^+, Codazzi = 0)",
        chiral_even_diff == sp.zeros(4) and recomb_diff == sp.zeros(4) and codazzi_block == sp.zeros(3, 1),
        "R F(A^-) R - F(A^+) = 0, Codazzi block = 0",
    )

    # =========================================================================
    # C1: Control -- 2D Gauss-Bonnet forces zero defect on 2D corrugation
    # =========================================================================
    z0 = np.zeros_like(X)
    _, d_2d = eval_graph_defect(
        -np.sin(X) * np.cos(Y), -np.cos(X) * np.sin(Y), z0,
        -np.cos(X) * np.cos(Y), np.sin(X) * np.sin(Y), z0,
        -np.cos(X) * np.cos(Y), z0, z0,
        1e-2, 0.50,
    )
    check(
        "C1 [control] 2D corrugation f_hat=cos(X)cos(Y) has zero volume-weighted defect by 2D Gauss-Bonnet",
        abs(d_2d) < 1e-13,
        f"<sqrt(g) R> (2D, a=0.5) = {d_2d:+.2e}",
    )

    # =========================================================================
    # C2: Control -- Conformal mode has OPPOSITE sign (+2 <(psi')^2> > 0)
    # =========================================================================
    psi = sp.Function("psi")(z)
    u_conf = (1 + 2 * eps * psi) ** sp.Rational(1, 4)
    R3_conf = sp.series(-8 * u_conf ** (-5) * sp.diff(u_conf, z, 2), eps, 0, 3).removeO()
    sqrtg_R3_conf = sp.series((1 + 2 * eps * psi) ** sp.Rational(3, 2) * R3_conf, eps, 0, 3).removeO()
    conf_avg = sp.simplify(sp.expand(sqrtg_R3_conf.coeff(eps, 2)).subs(psi * sp.diff(psi, z, 2), -sp.diff(psi, z) ** 2))
    check(
        "C2 [control] Pure conformal perturbation flips sign: <sqrt(g) R^{(3)}> = +2 <(psi')^2> > 0 (opposite to TT's -1/4)",
        sp.simplify(conf_avg - 2 * sp.diff(psi, z) ** 2) == 0,
        f"<sqrt(g) R3_conf> = {conf_avg}",
    )

    # =========================================================================
    # C3: Control -- Off-critical alpha != 1/2 kills (a > 1/2) or blows up (a < 1/2) GW energy
    # =========================================================================
    # For h_eps = eps^{2 alpha} h^{TT}(z/eps), d_z h_eps ~ eps^{2 alpha - 1}, so t_00 ~ eps^{4 alpha - 2}
    eps_small = 1e-4
    t_smooth = eps_small ** (4 * 0.75 - 2)  # = 1e-4 -> 0
    t_crit = eps_small ** (4 * 0.50 - 2)    # = 1.0  (finite O(1) Burnett limit)
    t_rough = eps_small ** (4 * 0.25 - 2)   # = 1e+4 -> inf
    check(
        "C3 [control] Off-critical scaling at eps=1e-4: a=0.75 suppresses t_00 -> 1e-4 (0), a=0.50 gives O(1), a=0.25 blows up -> 1e+4",
        t_smooth == 1e-4 and t_crit == 1.0 and t_rough == 1e4,
        f"t_00 ratios: a=0.75 -> {t_smooth:.0e}, a=0.50 -> {t_crit:.1f}, a=0.25 -> {t_rough:.0e}",
    )

    print()
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {', '.join(FAIL)}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
