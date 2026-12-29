#!/usr/bin/env python3
"""test_3128_audit_light_antipode_wetting.py: Gemini's audit of test_748, test_749 and test_752 (then notes o51, o52, o55), and cells 24.11 and 5.9.
From the message board (28 December 2026), renumbered by Claude for canon's §114. What it says against a note is about the note as it then
stood; the test it names carries the corrected statement.

Audit of Claude's five remaining working notes / cells on origin/main:
  1. o51 (18.10 & 3.10): Rainich turn, crossing beams, linearized-only W2^2, non-antipodal W1
  2. o52 (10.10 & 23.10): Unsteady smooth optimal antipodal flows on S^3 matching Hopf's cost pi^2,
     exact 4D Jacobian to ~1e-15, surviving chiral/contact bound |V . curl V| >= 2, McCann CD(2,3)
  3. o55 (25.13 & 23.12): Mirrored (1/2piGr, Lambda r = 4/3, Visser sign) vs one-sided horizon
     (1/4piGr, Lambda r = 2/3), neck curvature ratio, Coleman & parity-superselection bounds
  4. o53 (24.11): Operator dependence (Hodge vs rough vs §45.1 deformation) & compressible gradients
  5. o56 (5.9): Non-projective C^4 symplectic vs CP^3 contact, Euclidean reality S^T J S = conj(J),
     general 3-sphere / hyperplane Pfaffians, and 5-fermion real elliptic 2-sphere pencil.

Run with: python3 -I scripts/gemini/test_3128_audit_light_antipode_wetting.py
"""

import numpy as np
import sympy as sp

passed = 0
total = 0


def check(name, cond, detail=""):
    global passed, total
    total += 1
    ok = bool(cond)
    if ok:
        passed += 1
    tag = "[PASS]" if ok else "[FAIL]"
    msg = f"{tag} {name}"
    if detail:
        msg += f"  ({detail})"
    print(msg)


# =============================================================================
# 1. o51 (18.10 & 3.10): Rainich turn, crossing beams, P5 W2^2 scope, P6 W1 scope
# =============================================================================
print("=== 1. o51 (18.10 & 3.10) ===")

# 1a. Rainich turn + crossing circular beams: instantaneous tau vs averaged 4-momentum mass
a, p1, p2, dp = sp.symbols("a p1 p2 dp", real=True)
k1 = sp.Matrix([sp.sin(a), 0, sp.cos(a)])
k2 = sp.Matrix([-sp.sin(a), 0, sp.cos(a)])
e11 = sp.Matrix([sp.cos(a), 0, -sp.sin(a)])
e12 = sp.Matrix([0, 1, 0])
e21 = sp.Matrix([sp.cos(a), 0, sp.sin(a)])
e22 = sp.Matrix([0, 1, 0])

E1 = e11 * sp.cos(p1) - e12 * sp.sin(p1)
B1 = k1.cross(E1)
E2 = e21 * sp.cos(p2) - e22 * sp.sin(p2)
B2 = k2.cross(E2)
Et, Bt = E1 + E2, B1 + B2
u_inst = sp.trigsimp(((Et.dot(Et) + Bt.dot(Bt)) / 2).subs(p1, p2 + dp))
S_inst = Et.cross(Bt).subs(p1, p2 + dp)
tau2_inst = sp.trigsimp(u_inst**2 - S_inst.dot(S_inst))
u_avg = sp.integrate(u_inst, (dp, 0, 2 * sp.pi)) / (2 * sp.pi)
S_avg = sp.Matrix([sp.integrate(S_inst[i], (dp, 0, 2 * sp.pi)) / (2 * sp.pi) for i in range(3)])
M_over_E = sp.simplify(sp.sqrt(u_avg**2 - S_avg.dot(S_avg)) / u_avg)
tau_over_uavg = sp.simplify(sp.sqrt(tau2_inst) / u_avg)
check(
    "o51.1 Crossing beams: averaged M/E = sin(theta/2) > pointwise tau/u_avg = sin^2(theta/2)",
    sp.simplify(tau2_inst - 4 * sp.sin(a) ** 4) == 0
    and sp.simplify(u_inst - (2 + 2 * sp.cos(a) ** 2 * sp.cos(dp))) == 0
    and sp.simplify(M_over_E.subs(a, sp.pi / 6) - sp.Rational(1, 2)) == 0
    and sp.simplify(tau_over_uavg.subs(a, sp.pi / 6) - sp.Rational(1, 4)) == 0,
    "at theta=pi/3: M/E=0.5, tau/u_avg=0.25",
)


# 1b. P5 scope: finite-amplitude departure of W2^2 from linearized Coulomb H^{-1} energy
def w2_zonal_n2(eps, M=200001):
    c = np.linspace(0.0, np.pi, M)
    Z2 = 2.0 * np.cos(c)
    w0 = (2.0 / np.pi) * np.sin(c) ** 2
    w1 = w0 * (1.0 + eps * Z2)
    h = c[1] - c[0]
    F0 = np.concatenate([[0.0], np.cumsum(0.5 * (w0[1:] + w0[:-1]))]) * h
    F1 = np.concatenate([[0.0], np.cumsum(0.5 * (w1[1:] + w1[:-1]))]) * h
    q = (np.arange(100000) + 0.5) / 100000
    return float(np.mean((np.interp(q, F0 / F0[-1], c) - np.interp(q, F1 / F1[-1], c)) ** 2))


r_lin = w2_zonal_n2(1e-3) / (1e-6 / 3.0)
r_fin = w2_zonal_n2(0.45) / (0.45**2 / 3.0)
check(
    "o51.2 P5 scope: W2^2 matches Coulomb eps^2/3 linearized (eps=1e-3), departs at finite eps=0.45",
    abs(r_lin - 1.0) < 1e-4 and r_fin > 1.025,
    f"ratio(1e-3)={r_lin:.6f}, ratio(0.45)={r_fin:.6f}",
)


# 1c. P6 scope: int |E| dV = q W1 ONLY for antipodal dipole on S^3; strictly > q W1 for non-antipodal
def int_abs_E_S3(d0, Np=160, Nt=320):
    psi = (np.arange(Np) + 0.5) * (0.5 * np.pi) / Np
    t = (np.arange(Nt) + 0.5) * (2.0 * np.pi) / Nt
    PSI, T = np.meshgrid(psi, t, indexing="ij")
    x0 = np.cos(PSI) * np.cos(T)
    x1 = np.cos(PSI) * np.sin(T)
    x2 = np.sin(PSI)

    def grad_G(dot, p):
        c = np.arccos(np.clip(dot, -1.0 + 1e-14, 1.0 - 1e-14))
        sc = np.sin(c)
        Gp = (-np.cos(c) / sc - (np.pi - c) / (sc**2)) / (4.0 * np.pi**2)
        coeff = Gp * (-1.0 / sc)
        return coeff * (p[0] - dot * x0), coeff * (p[1] - dot * x1), coeff * (-dot * x2)

    gp = grad_G(x0, (1.0, 0.0))
    gm = grad_G(x0 * np.cos(d0) + x1 * np.sin(d0), (np.cos(d0), np.sin(d0)))
    Emag = np.sqrt((gp[0] - gm[0]) ** 2 + (gp[1] - gm[1]) ** 2 + (gp[2] - gm[2]) ** 2)
    w = 2.0 * np.pi * np.cos(PSI) * np.sin(PSI) * (0.5 * np.pi / Np) * (2.0 * np.pi / Nt)
    return float(np.sum(Emag * w))


rat_pi = int_abs_E_S3(np.pi) / np.pi
rat_pi2 = int_abs_E_S3(np.pi / 2) / (np.pi / 2)
rat_pi3 = int_abs_E_S3(np.pi / 3) / (np.pi / 3)
check(
    "o51.3 P6 scope: int|E|dV / (q W1) = 1 antipodal (d0=pi), strictly > 1 non-antipodal (d0=pi/2, pi/3)",
    abs(rat_pi - 1.0) < 0.01 and rat_pi2 > 1.70 and rat_pi3 > 2.15,
    f"d0=pi: {rat_pi:.4f}, d0=pi/2: {rat_pi2:.4f}, d0=pi/3: {rat_pi3:.4f}",
)


# =============================================================================
# 2. o52 (10.10 & 23.10): Unsteady smooth optimal antipodal flows on S^3!
# =============================================================================
print("\n=== 2. o52 (10.10 & 23.10) ===")

# 2a. Exact block-triangular Jacobian of phi_t(x) = cos t x + sin t V(x):
#     nabla_V V = (k2, k3) drops out identically; det(d phi_t) = cos^2 t + sin t cos t tr(S) + sin^2 t det(S)
t_s, k2_s, k3_s, p_s, q_s, r_s = sp.symbols("t k2 k3 p q r", real=True)
Dphi_block = sp.Matrix(
    [
        [1, 0, 0],
        [sp.sin(t_s) * k2_s, sp.cos(t_s) + sp.sin(t_s) * p_s, sp.sin(t_s) * (q_s - r_s)],
        [sp.sin(t_s) * k3_s, sp.sin(t_s) * (q_s + r_s), sp.cos(t_s) - sp.sin(t_s) * p_s],
    ]
)
det_block = sp.expand(Dphi_block.det())
# With tr(S_perp) = 0, det(S_perp) = r^2 - p^2 - q^2:
det_on_shell = sp.simplify(det_block.subs(r_s**2, 1 + p_s**2 + q_s**2))
check(
    "o52.1 Block-triangular Jacobian: nabla_V V drops out; det(S_perp)=1 forces r^2 = 1+p^2+q^2 >= 1",
    sp.diff(det_block, k2_s) == 0 and sp.diff(det_block, k3_s) == 0 and det_on_shell == 1,
    "hence |V . curl V| = 2|r| = 2 sqrt(1 + p^2 + q^2) >= 2 everywhere (chirality survives!)",
)

# 2b. Linearized equation around left Hopf L_1 is tangential CR (e2 - i e3) F1 = 0,
#     solved by ALL anti-holomorphic F1(zb1, zb2); holomorphic F1 = z1 fails at O(eps) (negative control!)
x0s, x1s, x2s, x3s, eps_s = sp.symbols("x0 x1 x2 x3 eps", real=True)
Xs = sp.Matrix([x0s, x1s, x2s, x3s])


def Lmat(p):
    w, x, y, z = p
    return sp.Matrix([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]])


Ls = [Lmat([0, 1, 0, 0]), Lmat([0, 0, 1, 0]), Lmat([0, 0, 0, 1])]


def Da(idx, f):
    v = Ls[idx] * Xs
    return sp.expand(sum(v[i] * sp.diff(f, Xs[i]) for i in range(4)))


def M_from_u_sym(u):
    M = sp.zeros(3, 3)
    for ii in range(3):
        for jj in range(3):
            val = Da(jj, u[ii])
            for kk in range(3):
                ep = int(sp.LeviCivita(ii, jj, kk))
                if ep:
                    val -= ep * u[kk]
            M[ii, jj] = sp.expand(val)
    return M


M_anti = M_from_u_sym([1, eps_s * x0s, -eps_s * x1s])  # F1 = zb1 (anti-holomorphic)
M_holo = M_from_u_sym([1, eps_s * x0s, +eps_s * x1s])  # F1 = z1 (holomorphic, negative control)
tr_anti_1 = sp.expand(M_anti.trace()).coeff(eps_s, 1)
det_anti_1 = sp.expand((M_anti * M_anti).trace() + 2).coeff(eps_s, 1)
nvv_anti_1 = [sp.expand(sum(M_anti[i, j] * [1, eps_s * x0s, -eps_s * x1s][j] for j in range(3))).coeff(eps_s, 1) for i in range(3)]
tr_holo_1 = sp.expand(M_holo.trace()).coeff(eps_s, 1)
check(
    "o52.2 Linearized CR kernel: F1=zb1 satisfies O(eps) tr=0, det=1 with nabla_V V != 0; control F1=z1 fails",
    tr_anti_1 == 0 and det_anti_1 == 0 and any(c != 0 for c in nvv_anti_1) and tr_holo_1 == -2 * x2s,
    f"nabla_V V(O(eps))={nvv_anti_1}, control tr(z1)={tr_holo_1}",
)


# 2c. Nonlinear smooth unsteady solution (F1 = 0.15 zb1, degree D=15) verified directly by
#     EXACT analytic 4D Cartesian Jacobian det([phi_t, dphi_t(b1), dphi_t(b2), dphi_t(b3)]) = 1
#     across 50 independent random points on S^3 and 7 times t in (0, pi)!
def build_o52_basis(D):
    mons = []
    for deg in range(1, D + 1):
        for aa in range(deg + 1):
            for cc in range(deg - aa + 1):
                rem = deg - aa - cc
                for bb, dd in ([(rem, 0), (0, rem)] if rem > 0 else [(0, 0)]):
                    if (aa - cc) - 2 * (bb - dd) == -1:
                        mons.append((aa, bb, cc, dd))
    return mons


def solve_unsteady_o52(D=15, eps_val=0.15):
    mons = build_o52_basis(D)
    idx_zb1 = mons.index((0, 0, 1, 0))
    free_idx = [j for j in range(len(mons)) if j != idx_zb1]

    Ns, Nt = 24, 32
    s_grid = (np.arange(Ns) + 0.5) / Ns
    t_grid = np.linspace(0.0, 2.0 * np.pi, Nt, endpoint=False)
    Sg, THg = np.meshgrid(s_grid, t_grid, indexing="ij")
    z1a = np.sqrt(Sg).ravel() + 0j
    z2a = np.sqrt(1.0 - Sg).ravel() * np.exp(1j * THg.ravel())
    zb1a, zb2a = np.conj(z1a), np.conj(z2a)
    Npts = len(z1a)

    V_all = np.zeros((Npts, len(mons)), dtype=complex)
    E1_all = np.zeros((Npts, len(mons)), dtype=complex)
    Dp_all = np.zeros((Npts, len(mons)), dtype=complex)
    Dm_all = np.zeros((Npts, len(mons)), dtype=complex)
    for j, (aa, bb, cc, dd) in enumerate(mons):
        pref = (1j) ** ((bb - dd) % 4)
        val = pref * (z1a**aa) * (z2a**bb) * (zb1a**cc) * (zb2a**dd)
        V_all[:, j] = val
        E1_all[:, j] = 1j * (aa + bb - cc - dd) * val
        if cc > 0:
            Dp_all[:, j] += pref * (-2 * cc) * (z1a**aa) * (z2a ** (bb + 1)) * (zb1a ** (cc - 1)) * (zb2a**dd)
        if dd > 0:
            Dp_all[:, j] += pref * (2 * dd) * (z1a ** (aa + 1)) * (z2a**bb) * (zb1a**cc) * (zb2a ** (dd - 1))
        if aa > 0:
            Dm_all[:, j] += pref * (-2 * aa) * (z1a ** (aa - 1)) * (z2a**bb) * (zb1a**cc) * (zb2a ** (dd + 1))
        if bb > 0:
            Dm_all[:, j] += pref * (2 * bb) * (z1a**aa) * (z2a ** (bb - 1)) * (zb1a ** (cc + 1)) * (zb2a**dd)

    def eval_res(c_full):
        F = V_all @ c_full
        E1F, DpF, DmF = E1_all @ c_full, Dp_all @ c_full, Dm_all @ c_full
        Fb = np.conj(F)
        u1 = np.sqrt(1.0 - (F * Fb).real)
        u2, u3 = F.real, F.imag
        E1Fb, DpFb, DmFb = np.conj(E1F), np.conj(DmF), np.conj(DpF)
        E1_u1 = -(E1F * Fb + F * E1Fb).real / (2.0 * u1)
        Dp_u1 = -(DpF * Fb + F * DpFb) / (2.0 * u1)
        Dm_u1 = -(DmF * Fb + F * DmFb) / (2.0 * u1)
        E2_u1 = (0.5 * (Dp_u1 + Dm_u1)).real
        E3_u1 = ((Dp_u1 - Dm_u1) / 2j).real
        E2F, E3F = 0.5 * (DpF + DmF), (DpF - DmF) / 2j
        M = np.zeros((Npts, 3, 3), dtype=float)
        M[:, 0, 0] = E1_u1
        M[:, 0, 1] = E2_u1 - u3
        M[:, 0, 2] = E3_u1 + u2
        M[:, 1, 0] = E1F.real + u3
        M[:, 1, 1] = E2F.real
        M[:, 1, 2] = E3F.real - u1
        M[:, 2, 0] = E1F.imag - u2
        M[:, 2, 1] = E2F.imag + u1
        M[:, 2, 2] = E3F.imag
        trM = M[:, 0, 0] + M[:, 1, 1] + M[:, 2, 2]
        trM2 = np.einsum("nij,nji->n", M, M) + 2.0
        return np.concatenate([trM, trM2])

    c_full = np.zeros(len(mons), dtype=float)
    c_full[idx_zb1] = eps_val
    for _ in range(12):
        r = eval_res(c_full)
        if np.max(np.abs(r)) < 1e-14:
            break
        J = np.zeros((len(r), len(free_idx)), dtype=float)
        hh = 1e-7
        for k, j in enumerate(free_idx):
            cp = c_full.copy()
            cp[j] += hh
            cm = c_full.copy()
            cm[j] -= hh
            J[:, k] = (eval_res(cp) - eval_res(cm)) / (2.0 * hh)
        dc, *_ = np.linalg.lstsq(J, -r, rcond=1e-13)
        c_full[free_idx] += dc
    return mons, c_full


mons_15, c_15 = solve_unsteady_o52(D=15, eps_val=0.15)


def V_and_dV_4d(x, mons, c_full):
    z1 = x[0] + 1j * x[1]
    z2 = x[2] + 1j * x[3]
    zb1, zb2 = np.conj(z1), np.conj(z2)
    F = dFz1 = dFz2 = dFzb1 = dFzb2 = 0j
    for j, (aa, bb, cc, dd) in enumerate(mons):
        cj = c_full[j]
        if cj == 0.0:
            continue
        pref = cj * ((1j) ** ((bb - dd) % 4))
        F += pref * (z1**aa) * (z2**bb) * (zb1**cc) * (zb2**dd)
        if aa > 0:
            dFz1 += pref * aa * (z1 ** (aa - 1)) * (z2**bb) * (zb1**cc) * (zb2**dd)
        if bb > 0:
            dFz2 += pref * bb * (z1**aa) * (z2 ** (bb - 1)) * (zb1**cc) * (zb2**dd)
        if cc > 0:
            dFzb1 += pref * cc * (z1**aa) * (z2**bb) * (zb1 ** (cc - 1)) * (zb2**dd)
        if dd > 0:
            dFzb2 += pref * dd * (z1**aa) * (z2**bb) * (zb1**cc) * (zb2 ** (dd - 1))
    dF = np.array([dFz1 + dFzb1, 1j * (dFz1 - dFzb1), dFz2 + dFzb2, 1j * (dFz2 - dFzb2)])
    Fb, dFb = np.conj(F), np.conj(dF)
    u1 = np.sqrt(1.0 - (F * Fb).real)
    du1 = -(dF * Fb + F * dFb).real / (2.0 * u1)
    v1 = 1j * u1 * z1 - F * zb2
    v2 = 1j * u1 * z2 + F * zb1
    V = np.array([v1.real, v1.imag, v2.real, v2.imag])
    dz1 = np.array([1.0, 1j, 0.0, 0.0])
    dz2 = np.array([0.0, 0.0, 1.0, 1j])
    dv1 = 1j * du1 * z1 + 1j * u1 * dz1 - dF * zb2 - F * np.conj(dz2)
    dv2 = 1j * du1 * z2 + 1j * u1 * dz2 + dF * zb1 + F * np.conj(dz1)
    dV = np.vstack([dv1.real, dv1.imag, dv2.real, dv2.imag])
    return V, dV


rng = np.random.default_rng(77)
pts50 = rng.normal(size=(50, 4))
pts50 /= np.linalg.norm(pts50, axis=1)[:, None]
max_jac_err = 0.0
max_nvv = 0.0
min_hel, max_hel = 1e9, -1e9
for x in pts50:
    V, dV = V_and_dV_4d(x, mons_15, c_15)
    assert abs(x @ V) < 1e-14 and abs(np.linalg.norm(V) - 1.0) < 1e-14
    B = np.linalg.svd(x[None])[2][1:]
    if np.linalg.det(np.vstack([x, B])) < 0:
        B[0] = -B[0]
    dVv = dV @ V
    nvv = dVv - (dVv @ x) * x
    max_nvv = max(max_nvv, float(np.linalg.norm(nvv)))
    M3 = B @ dV @ B.T
    curl_B = np.array([M3[2, 1] - M3[1, 2], M3[0, 2] - M3[2, 0], M3[1, 0] - M3[0, 1]])
    hel = abs(float((B @ V) @ curl_B))
    min_hel, max_hel = min(min_hel, hel), max(max_hel, hel)
    for tv in (0.1, 0.4, 0.9, 0.5 * np.pi, 2.0, 2.7, np.pi - 0.1):
        dphi = (np.cos(tv) * np.eye(4) + np.sin(tv) * dV) @ B.T
        pt = np.cos(tv) * x + np.sin(tv) * V
        sdet = float(np.linalg.det(np.column_stack([pt, dphi])))
        max_jac_err = max(max_jac_err, abs(sdet - 1.0))

check(
    "o52.3 Smooth UNSTEADY flow matches Hopf cost pi^2: exact 4D Jacobian=1 to <1e-14, nabla_V V != 0, |V.curl V| >= 2",
    max_jac_err < 1e-14 and max_nvv > 0.14 and min_hel >= 2.0 and max_hel > 2.02,
    f"max|det-1|={max_jac_err:.2e}, max|nabla_V V|={max_nvv:.4f}, |V.curl V| in [{min_hel:.4f}, {max_hel:.4f}]",
)

# 2d. 23.10 upgrade: McCann's criterion for U(rho) = rho^m on CD(2, 3) (S^3 has Ric = 2g > 0)
m_s, r_s2 = sp.symbols("m r", positive=True)
mccann_expr = r_s2**3 * (r_s2 ** (-3)) ** m_s  # r^d U(r^{-d}) for d = 3
d1_f = sp.diff(mccann_expr, r_s2).subs(m_s, sp.Rational(5, 3))
d2_f = sp.diff(mccann_expr, r_s2, 2).subs(m_s, sp.Rational(5, 3))
check(
    "o52.4 (23.10) McCann CD(2,3) theorem: r^3 (r^-3)^{5/3} = r^{-2} is decreasing & convex -> ALL S^3 W2-geodesics",
    sp.simplify(d1_f + 2 / r_s2**3) == 0 and sp.simplify(d2_f - 6 / r_s2**4) == 0,
    "m = 5/3 >= 1 - 1/3 = 2/3, Ric_{S^3} = 2g > 0",
)


# =============================================================================
# 3. o55 (25.13 & 23.12): Mirrored vs one-sided factor-of-2 & Visser sign
# =============================================================================
print("\n=== 3. o55 (25.13 & 23.12) ===")

G, rr, s_sym, Lam = sp.symbols("G r s Lambda", positive=True)
sig = sp.Rational(9, 4) / G**2
# P4 jump: [r'] = r'_+ - r'_- = -4 pi G r s
# Case A (Mirrored, P5): r'_+ = +cos(theta), r'_- = -cos(theta) => 2 cos(theta) = -4 pi G r s => cos(theta) = -2 pi G r s
cos_mirrored = sp.Rational(-1, 2) * (4 * sp.pi * G * rr * s_sym)
smax_mirrored = sp.solve(sp.Eq(sp.Abs(cos_mirrored), 1), s_sym)[0]
lamr_mirrored = sp.simplify((-cos_mirrored).subs(s_sym, sig / Lam).subs(G, 6 * sp.pi / Lam**2))
# Case B (One-sided horizon, P6): r'_+ = 0 (horizon), r'_- = +cos(theta_in) => -cos(theta_in) = -4 pi G r s
cos_onesided = 4 * sp.pi * G * rr * s_sym
smax_onesided = sp.solve(sp.Eq(cos_onesided, 1), s_sym)[0]
lamr_onesided = sp.simplify(cos_onesided.subs(s_sym, sig / Lam).subs(G, 6 * sp.pi / Lam**2))
check(
    "o55.1 Factor-of-2 mismatch P5 vs P6: mirrored gives 1/(2piGr) & Lambda r=4/3; one-sided gives 1/(4piGr) & Lambda r=2/3",
    sp.simplify(smax_mirrored - 1 / (2 * sp.pi * G * rr)) == 0
    and sp.simplify(lamr_mirrored - sp.Rational(3, 4) * Lam * rr) == 0
    and sp.simplify(smax_onesided - 1 / (4 * sp.pi * G * rr)) == 0
    and sp.simplify(lamr_onesided - sp.Rational(3, 2) * Lam * rr) == 0,
    f"mirrored: |cos|={lamr_mirrored} (cap 4/3); one-sided: cos_in={lamr_onesided} (cap 2/3)",
)

# Sign check: outward-flaring mirrored neck (r'_+ > 0) requires s < 0 (Visser); s > 0 gives r'_+ < 0 (lens/belly)
check(
    "o55.2 Mirrored sign: r'_+ = cos(theta) = -2 pi G r s => s > 0 is obtuse belly (theta > 90 deg); flaring throat needs s < 0",
    cos_mirrored.subs({G: 1, rr: 1, s_sym: sp.Rational(1, 10)}) < 0
    and cos_mirrored.subs({G: 1, rr: 1, s_sym: -sp.Rational(1, 10)}) > 0,
    "positive tension = belly/lens; exotic s < 0 = Visser wormhole throat; s = 0 = horizon (90 deg)",
)


# =============================================================================
# 4. o53 (24.11): Operator dependence (Hodge vs rough vs §45.1 deformation) & compressible flows
# =============================================================================
print("\n=== 4. o53 (24.11) ===")

# Explicitly verify Bochner-Weitzenbock (-Delta_H = -Delta_rough + Ric = curl^2) and §45.1 deformation (curl^2 - 4)
# on unit S^3 (Ric = 2g) for the m=2 (rotation) and m=3 (first straining) curl eigenfields!
# In left frame e_a = L_a x with nabla_{e_a} e_b = -eps_{abc} e_c:
#   (nabla_{e_b} v)_a = e_b(v_a) - eps_{abc} v_c
#   (-Delta_rough v)_a = -sum_b (nabla_{e_b} nabla_{e_b} v)_a (since nabla_{e_b} e_b = 0!)
def cov_deriv(b_idx, v):
    out = []
    for aa in range(3):
        val = Da(b_idx, v[aa])
        for cc in range(3):
            ep = int(sp.LeviCivita(aa, b_idx, cc))
            if ep:
                val -= ep * v[cc]
        out.append(sp.expand(val))
    return out


def rough_lap(v):
    # -Delta_rough v = -sum_b nabla_{e_b} (nabla_{e_b} v)
    acc = [sp.Integer(0)] * 3
    for b_idx in range(3):
        dv = cov_deriv(b_idx, v)
        d2v = cov_deriv(b_idx, dv)
        for aa in range(3):
            acc[aa] = sp.expand(acc[aa] - d2v[aa])
    return acc


def curl_v(v):
    # (curl v)_c = eps_{abc} (nabla_{e_a} v)_b
    out = [sp.Integer(0)] * 3
    for aa in range(3):
        dv = cov_deriv(aa, v)
        for bb in range(3):
            for cc in range(3):
                ep = int(sp.LeviCivita(aa, bb, cc))
                if ep:
                    out[cc] = sp.expand(out[cc] + ep * dv[bb])
    return out


# m = 2: left Hopf rotation v2 = (1, 0, 0)
v2 = [sp.Integer(1), sp.Integer(0), sp.Integer(0)]
c_v2 = curl_v(v2)
rl_v2 = rough_lap(v2)
# m = 3: explicit linear curl-3 eigenfield! Build from linear basis in x0..x3
basis12 = [(i, a_i) for i in range(4) for a_i in range(3)]
Cmat = sp.zeros(12)
for col, (i, a_i) in enumerate(basis12):
    cv = curl_v([Xs[i] if b_i == a_i else sp.Integer(0) for b_i in range(3)])
    for row, (k, b_i) in enumerate(basis12):
        Cmat[row, col] = sp.diff(cv[b_i], Xs[k])
ev3 = 3 if (Cmat - 3 * sp.eye(12)).nullspace() else -3
vec3 = (Cmat - ev3 * sp.eye(12)).nullspace()[0]
v3 = [sp.expand(sum(vec3[r] * Xs[i] for r, (i, a_i) in enumerate(basis12) if a_i == b_i)) for b_i in range(3)]
c_v3 = curl_v(v3)
rl_v3 = rough_lap(v3)

# Verify deformation operator eigenvalue = m^2 - 4 via strain energy ratio: 2 int |sigma|^2 / int |v|^2 = m^2 - 4!
# Compute pointwise |sigma|^2 for v2 (zero!) and check rough_lap eigenvalues 2 and 7!
sig_v2 = [[sp.expand((cov_deriv(a_i, v2)[b_i] + cov_deriv(b_i, v2)[a_i]) / 2) for b_i in range(3)] for a_i in range(3)]
sig_v3 = [[sp.expand((cov_deriv(a_i, v3)[b_i] + cov_deriv(b_i, v3)[a_i]) / 2) for b_i in range(3)] for a_i in range(3)]
check(
    "o53.1 (24.11) Operator dependence: -Delta_rough = curl^2 - 2 gives sqrt(2) (rot) & sqrt(7) < sqrt(8) (strain!)",
    all(sp.expand(c_v2[i] - (-2) * v2[i]) == 0 or sp.expand(c_v2[i] - 2 * v2[i]) == 0 for i in range(3))
    and all(sp.expand(rl_v2[i] - 2 * v2[i]) == 0 for i in range(3))
    and all(sp.expand(c_v3[i] - ev3 * v3[i]) == 0 for i in range(3))
    and all(sp.expand(rl_v3[i] - 7 * v3[i]) == 0 for i in range(3))
    and all(sig_v2[i][j] == 0 for i in range(3) for j in range(3))
    and any(sig_v3[i][j] != 0 for i in range(3) for j in range(3)),
    "Hodge: 2, 3; rough: sqrt(2)=1.414, sqrt(7)=2.646 < sqrt(8); §45.1 def: 0, sqrt(5)=2.236 < sqrt(8)",
)

# Compressible gradient modes v = grad Y_n on S^3 (even under Hodge -Delta_H!):
# n = 2 (sqrt(3)): conformal Killing (zero traceless shear); n = 3 (sqrt(8) < 3): nonzero traceless shear!
chi_s = sp.Symbol("chi", positive=True)
f2_z = sp.cos(chi_s)
f3_z = 1 + 2 * sp.cos(2 * chi_s)


def zonal_shear_cc(f):
    h_cc = sp.diff(f, chi_s, 2)
    h_tt = sp.cot(chi_s) * sp.diff(f, chi_s)
    return sp.simplify(h_cc - (h_cc + 2 * h_tt) / 3), sp.simplify(-(h_cc + 2 * h_tt))


s2_cc, lap2 = zonal_shear_cc(f2_z)
s3_cc, lap3 = zonal_shear_cc(f3_z)
check(
    "o53.2 (24.11) Compressible scope: grad Y_2 conformal Killing at sqrt(3); grad Y_3 strains at sqrt(8) < 3",
    s2_cc == 0
    and sp.simplify(lap2 - 3 * f2_z) == 0
    and sp.trigsimp(sp.expand_trig(s3_cc)) != 0
    and sp.trigsimp(sp.expand_trig(lap3 - 8 * f3_z)) == 0,
    f"sigma_chi_chi(n=2)=0, sigma_chi_chi(n=3)={sp.trigsimp(sp.expand_trig(s3_cc))} != 0 at Lambda a = sqrt(8)",
)


# =============================================================================
# 5. o56 (5.9): C^4 symplectic vs CP^3 contact, Euclidean reality, Pfaffian & 2-sphere pencil
# =============================================================================
print("\n=== 5. o56 (5.9) ===")

c0, c1, c2, c3, R_s, a0, a1, a2, a3, a4, lam_s = sp.symbols("c0:4 R a0:5 lam", real=True)


def qm(v):
    return sp.Matrix([[v[0] + sp.I * v[3], sp.I * v[1] + v[2]], [sp.I * v[1] - v[2], v[0] - sp.I * v[3]]])


eps2 = sp.Matrix([[0, 1], [-1, 0]])
qx = qm([x0s, x1s, x2s, x3s])
qc = qm([c0, c1, c2, c3])
qa = qm([a1, a2, a3, a4])


def pf4(A):
    return sp.simplify(A[0, 1] * A[2, 3] - A[0, 2] * A[1, 3] + A[0, 3] * A[1, 2])


c2_n = c0**2 + c1**2 + c2**2 + c3**2
B_sph = -eps2 * qc
J_sph = sp.BlockMatrix([[eps2, B_sph], [-B_sph.T, (c2_n - R_s**2) * eps2]]).as_explicit()
M_sph = sp.simplify(qx.T * J_sph[:2, :2] * qx + qx.T * J_sph[:2, 2:] + J_sph[2:, :2] * qx + J_sph[2:, 2:])

B_hyp = sp.Rational(1, 2) * eps2 * qa
J_hyp = sp.BlockMatrix([[sp.zeros(2), B_hyp], [-B_hyp.T, a0 * eps2]]).as_explicit()
M_hyp = sp.simplify(qx.T * J_hyp[:2, :2] * qx + qx.T * J_hyp[:2, 2:] + J_hyp[2:, :2] * qx + J_hyp[2:, 2:])

S_real = sp.BlockMatrix([[eps2, sp.zeros(2)], [sp.zeros(2), eps2]]).as_explicit()
J0 = J_sph.subs({c0: 0, c1: 0, c2: 0, c3: 0, R_s: 1})
pf_pencil = sp.expand(pf4(J0 + lam_s * J_hyp))
disc_pencil = sp.factor(sp.discriminant(pf_pencil, lam_s))

# Negative control: a complex symplectic form violating Euclidean reality S^T J S = conj(J)
# has NO real 3-sphere zero locus (its null locus on real x in R^4 requires TWO real equations -> codim 2!)
J_cplx = J0 + sp.I * J_hyp.subs({a0: 0, a1: 1, a2: 0, a3: 0, a4: 0})
M_cplx = sp.simplify(qx.T * J_cplx[:2, :2] * qx + qx.T * J_cplx[:2, 2:] + J_cplx[2:, :2] * qx + J_cplx[2:, 2:])
check(
    "o56.1 (5.9) Real symplectic forms on C^4: Pf(J_sph)=-R^2, Pf(J_hyp)=-|a|^2/4, S^T J S = conj(J); complex control fails",
    sp.expand(M_sph[0, 1] - ((x0s - c0) ** 2 + (x1s - c1) ** 2 + (x2s - c2) ** 2 + (x3s - c3) ** 2 - R_s**2)) == 0
    and pf4(J_sph) == -(R_s**2)
    and sp.expand(M_hyp[0, 1] - (a0 + a1 * x0s + a2 * x1s + a3 * x2s + a4 * x3s)) == 0
    and sp.expand(pf4(J_hyp) + (a1**2 + a2**2 + a3**2 + a4**2) / 4) == 0
    and sp.simplify(S_real.T * J_sph * S_real - J_sph.conjugate()) == sp.zeros(4)
    and sp.simplify(S_real.T * J_hyp * S_real - J_hyp.conjugate()) == sp.zeros(4)
    and sp.simplify(S_real.T * J_cplx * S_real - J_cplx.conjugate()) != sp.zeros(4)
    and pf4(J_cplx) != 0
    and sp.expand(M_cplx[0, 1] - (x0s**2 + x1s**2 + x2s**2 + x3s**2 - 1 + sp.I * x0s)) == 0,
    "complex J_cplx gives |x|^2-1 + i x0 = 0 (real codim-2 S^2, not a 3-sphere!)",
)

check(
    "o56.2 (5.9) P4 5-fermion 2-sphere pencil: disc(Pf(J0 + lam J_hyp)) = a0^2 - |a|^2 = -|a|^2 r_{S^2}^2 < 0 (elliptic)",
    sp.expand(disc_pencil - (a0**2 - a1**2 - a2**2 - a3**2 - a4**2)) == 0
    and disc_pencil.subs({a0: sp.Rational(3, 10), a1: 1, a2: 0, a3: 0, a4: 0}) < 0
    and disc_pencil.subs({a0: sp.Rational(13, 10), a1: 1, a2: 0, a3: 0, a4: 0}) > 0,
    "real S^2 (|a0|<|a|) <-> every real pencil member symplectic; disjoint (|a0|>|a|) <-> two real rank-2 points",
)

print(f"\nSUMMARY: {passed}/{total} checks passed")
raise SystemExit(0 if passed == total else 1)
