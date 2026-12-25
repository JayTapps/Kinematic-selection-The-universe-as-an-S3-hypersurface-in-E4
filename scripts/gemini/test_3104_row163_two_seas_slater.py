#!/usr/bin/env python3
"""
test_3104 -- TWO-SEAS SLATER DETERMINANT IDENTITY AND EXACT REFLECTION SYMMETRIES
FOR THE HURWITZ-UNIT OVERLAP OPERATOR (G-37 ITEM 1).

Ledger row 163; derivation §109.4 ("What is left", the two-seas route); Narayanan and Neuberger
(hep-lat/9307006), Narayanan (hep-lat/9802018).

Conventions. Exact position-space conventions of test_700:
  - Hermitian Euclidean gamma matrices, gamma_4 along the advance unit (0,0,0,1),
    gamma_5 = gamma_1 gamma_2 gamma_3 gamma_4 = diag(+1,+1,-1,-1).
  - Hurwitz lattice H = Z^4 u (Z + 1/2)^4 in doubled integer coordinates v in Z^4 with all four
    components of the same parity, torus periods 2*L = (2*L_0, 2*L_1, 2*L_2, 2*L_3) for
    L = (2,2,2,4) (N_s = 64, N = 512) and L = (2,2,2,6) (N_s = 96, N = 768).
  - 24 Hurwitz units u in H with |u| = 1 (doubled integer steps of norm^2 = 4), Wilson kernel
    D_W(-M_0) = (-M_0 + 4) I + (1/6) sum_u ap(v, u) (-I + (u.gamma)/2) U(v, u), with antiperiodic
    boundary condition ap = -1 when v_3 + u_3 < 0 or >= 2*L_3.
  - Hermitian Wilson operator H_W = gamma_5 D_W(-M_0), spectral projectors
    P_+ = (1 + sgn(H_W))/2, P_- = (1 - sgn(H_W))/2, massless overlap
    D_ov = M_0 (1 + gamma_5 sgn(H_W)), massive overlap D(m) = (1 - mu) D_ov + m with mu = m/(2*M_0).
  - Site reflection theta(v) = (v_0, v_1, v_2, -v_3 mod 2*L_3) and gauge reflection
    (theta U)(v, u) = U(theta v, theta u). Because test_700's antiperiodic seam sits at v_3 = 0,
    the exact unitary reflection operator is (R psi)(v) = eta(v) gamma_4 psi(theta v) with
    eta(v) = -1 at v_3 = 0 and +1 elsewhere, and R_5 = gamma_5 R.
  - The two Dirac seas: |Omega_+> = wedge_{k=1}^{N/2} v_{+,k} is the filled negative-eigenvalue
    sea of +gamma_5 = lim_{M_1 -> +inf} sgn(gamma_5 D_W(+M_1)); |Omega_-> = wedge_{k=1}^{N_-} v_{-,k}
    is the filled negative-eigenvalue sea of H_W = gamma_5 D_W(-M_0) (rank N_- = N/2 - Q, where
    Q = (1/2) tr sgn(H_W) is the topological index).

Pre-registered checks:
  P1 [numeric, tol 1e-13] Exact reflection symmetries in arbitrary (non-reflection-symmetric) SU(2)
                          fields on L = (2,2,2,4) and (2,2,2,6):
                          ||R D_W[U]^dag R^dag - D_W[theta U]|| < 1e-13,
                          ||R_5 H_W[U] R_5^dag + H_W[theta U]|| < 1e-13,
                          ||R_5 P_+[U] R_5^dag - P_-[theta U]|| < 1e-13 (exact sea swap),
                          ||R D_ov[U]^dag R^dag - D_ov[theta U]|| < 1e-13, and
                          det D_ov[theta U] = det D_ov[U] >= 0 (rel err < 1e-12).
  P2 [numeric, tol 1e-11] Free massless two-seas Slater determinant identity on L = (2,2,2,4) and
                          L = (2,2,2,6) at M_0 = 0.45:
                          det(D_ov/(2*M_0)) = |<Omega_+|Omega_->|^2 = |det(v_+^dag v_-)|^2
                                            = prod_k cos^2(theta_k), rel err < 1e-11.
  P3 [numeric, tol 1e-11] Interacting massless two-seas Slater determinant identity in arbitrary
                          (non-reflection-symmetric) random SU(2) fields on L = (2,2,2,4)
                          (g_s = 0.3, 0.8, 1.5) and L = (2,2,2,6) (g_s = 0.3, 0.8):
                          |<Omega_+|Omega_->|^2 = det(D_ov[U]/(2*M_0)), rel err < 1e-11.
  P4 [numeric, tol 1e-10] Massive overlap and opposite-mass-sign limit on L = (2,2,2,4):
                          (a) for m = 0.2 (free and random SU(2) g_s = 0.8),
                              det(D(m)/(2*M_0)) = prod_k (cos^2(theta_k) + mu^2 sin^2(theta_k)),
                              rel err < 1e-11;
                          (b) filled negative sea |Omega(M_1)> of gamma_5 D_W(+M_1) (opposite mass
                              sign) converges monotonically to |<Omega_+|Omega_->|^2 as O(1/M_1)
                              over M_1 = 10, 1e2, 1e4, 1e6, with rel_diff < 1e-4 at M_1 = 1e6 and
                              M_1 * rel_diff converging to a finite constant within 1% between
                              M_1 = 1e4 and 1e6.
  P5 [numeric, tol 1e-10] Non-trivial topological sector (Q != 0) on L = (2,2,2,4): on both the
                          smooth constant-flux SU(2) torus bundle (m_01 = m_23 = 1, M_0 = 1.2 ->
                          Q = 2) and a localized BPST SU(2) instanton (rho = 0.5, M_0 = 1.0 ->
                          Q = 1), dim(Omega_-) = N/2 - Q != N/2 = dim(Omega_+) so
                          <Omega_+|Omega_-> = 0 identically and |det(D_ov/(2*M_0))| < 1e-10 with
                          |Q| exact zero modes; massive det(D(m)/(2*M_0)) matches Halmos's exact
                          formula mu^{|Q|} prod_{j=1}^{min(N/2, N/2-Q)} (sigma_j^2 + mu^2(1-sigma_j^2))
                          to rel err < 1e-10.
  C1 [control - must fail] (a) Omitting eta(0) = -1 breaks R D_W^dag R^dag = D_W[theta U] at O(1)
                           (err > 0.1); (b) same-sign-mass seas give |<Omega_-|Omega_->|^2 = 1 !=
                           det(D_ov/(2*M_0)) (rel err > 0.5); (c) flipping sgn(H_W) -> -sgn(H_W)
                           breaks the overlap identity (rel err > 0.5).

Re-posed checks (first run, 24 December 2026):
  - P4(b): First run tested rel_diff < 1e-10 at M_1 = 1e6 and failed with rel_diff = 2.34e-5
    (1e1 -> 3.35, 1e2 -> 2.48e-1, 1e4 -> 2.35e-3, 1e6 -> 2.34e-5). Reason: H_W(+M_1) = M_1 gamma_5
    + gamma_5 D_W(0) perturbs the sea |Omega(M_1)> at O(1/M_1), giving a linear O(1/M_1) first-order
    shift in |<Omega(M_1)|Omega_->|^2 (only |<Omega(M_1)|Omega_+>|^2 is O(1/M_1^2)). Re-posed to
    verify monotonic convergence with exact O(1/M_1) scaling (M_1 * rel_diff constant to < 1%).
  - P5: First run evaluated the constant-flux bundle (m_01 = m_23 = 1) on the small 2^3 x 4 torus
    at M_0 = 0.45 and got Q = 0 (massive Halmos formula still matched to 2.93e-14). Reason: on
    L = (2,2,2,4) the flux F_01 = pi/2 pushes the spectral flow crossing of H_W above M_0 = 0.45
    (crossing occurs near M_0 ~ 1.0, giving Q = 2 at M_0 = 1.2 and Q = 1 for BPST rho = 0.5 at
    M_0 = 1.0). Re-posed to test both Q = 2 (constant-flux, M_0 = 1.2) and Q = 1 (BPST, M_0 = 1.0).

Runs under python3 -I with numpy only.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import math
import sys
from itertools import product
import numpy as np

FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
Z2 = np.zeros((2, 2), complex)
g4 = np.block([[Z2, I2], [I2, Z2]])
GAM = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [g4]
g5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
I4 = np.eye(4, dtype=complex)
G4c = np.kron(g4, I2)

UNITS = [tuple(sg if k == i else 0.0 for k in range(4)) for i in range(4) for sg in (-1.0, 1.0)]
UNITS += [tuple(x / 2 for x in s) for s in product((-1.0, 1.0), repeat=4)]


def make_hurwitz(L):
    L3 = L[3]
    st = [v for v in product(*(range(2 * x) for x in L)) if len(set(c % 2 for c in v)) == 1]
    Ns = len(st)
    idx = {v: i for i, v in enumerate(st)}
    us = [tuple(int(round(2 * c)) for c in u) for u in UNITS]
    u_idx = {u: k for k, u in enumerate(us)}
    mir = np.array([idx[(v[0], v[1], v[2], (-v[3]) % (2 * L3))] for v in st])
    mir_u = np.array([u_idx[(u[0], u[1], u[2], -u[3])] for u in us])
    spin_hop = np.array([-(1.0 / 6.0) * I4 + (1.0 / 6.0) * sum((u[mu] / 2.0) * GAM[mu] for mu in range(4)) for u in us])
    G5_diag = np.tile(np.repeat([1.0, 1.0, -1.0, -1.0], 2), Ns)
    eta = np.array([-1.0 if v[3] == 0 else 1.0 for v in st])

    edges, seen = [], {}
    dir_map = np.zeros((Ns, 24), int)
    dir_rev = np.zeros((Ns, 24), bool)
    nbr = np.zeros((Ns, 24), int)
    ap = np.ones((Ns, 24))
    for i, v in enumerate(st):
        for ku, u in enumerate(us):
            j = idx[tuple((v[k] + u[k]) % (2 * L[k]) for k in range(4))]
            kneg = u_idx[tuple(-c for c in u)]
            nbr[i, ku] = j
            ap[i, ku] = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= 2 * L3) else 1.0
            if (i, ku) in seen:
                eid, rev = seen[(i, ku)]
            else:
                eid = len(edges)
                edges.append((i, j, ku, kneg))
                seen[(i, ku)] = (eid, False)
                seen[(j, kneg)] = (eid, True)
                rev = False
            dir_map[i, ku] = eid
            dir_rev[i, ku] = rev

    mir_edge = np.zeros(len(edges), int)
    mir_edge_rev = np.zeros(len(edges), bool)
    for eid, (i, j, ku, kneg) in enumerate(edges):
        mi, mku = mir[i], mir_u[ku]
        mir_edge[eid] = dir_map[mi, mku]
        mir_edge_rev[eid] = dir_rev[mi, mku]

    return dict(
        L=L, st=st, Ns=Ns, idx=idx, us=us, u_idx=u_idx, mir=mir, mir_u=mir_u,
        spin_hop=spin_hop, G5_diag=G5_diag, eta=eta, edges=edges, Ne=len(edges),
        dir_map=dir_map, dir_rev=dir_rev, nbr=nbr, ap=ap,
        mir_edge=mir_edge, mir_edge_rev=mir_edge_rev,
    )


def reflect_gauge(lat, U):
    Ut = np.empty_like(U)
    for eid in range(lat["Ne"]):
        meid = lat["mir_edge"][eid]
        mrev = lat["mir_edge_rev"][eid]
        Ut[meid] = U[eid].conj().T if mrev else U[eid]
    return Ut


def rand_su2(rg, Ne, gs):
    U = np.zeros((Ne, 2, 2), complex)
    for e in range(Ne):
        a = rg.normal(size=3) * gs
        th = np.linalg.norm(a)
        if th < 1e-14:
            U[e] = I2
        else:
            n = a / th
            U[e] = math.cos(th) * I2 + 1j * math.sin(th) * (n[0] * s1 + n[1] * s2 + n[2] * s3)
    return U


def build_Dw(lat, U, mass):
    """Build D_W(mass) = (mass + 4) I + hopping. For overlap kernel pass mass = -M0."""
    Ns = lat["Ns"]
    ar = np.arange(Ns)
    U_dag = U.conj().transpose(0, 2, 1)
    D = np.zeros((Ns, 4, 2, Ns, 4, 2), dtype=complex)
    D[ar, :, :, ar, :, :] = (mass + 4.0) * np.eye(8).reshape(4, 2, 4, 2)
    for ku in range(24):
        eids = lat["dir_map"][:, ku]
        revs = lat["dir_rev"][:, ku]
        Udir = np.where(revs[:, None, None], U_dag[eids], U[eids])
        D[ar, :, :, lat["nbr"][:, ku], :, :] += np.einsum(
            "n,ab,ncd->nacbd", lat["ap"][:, ku], lat["spin_hop"][ku], Udir
        )
    return D.reshape(8 * Ns, 8 * Ns)


def build_R(lat, use_eta=True):
    Ns = lat["Ns"]
    R = np.zeros((Ns, 8, Ns, 8), complex)
    for i in range(Ns):
        sgn = lat["eta"][i] if use_eta else 1.0
        R[i, :, lat["mir"][i], :] = sgn * G4c
    return R.reshape(8 * Ns, 8 * Ns)


def overlap_and_seas(lat, U, M0):
    Ns = lat["Ns"]
    N = 8 * Ns
    Dw = build_Dw(lat, U, -M0)
    Hw = lat["G5_diag"][:, None] * Dw
    ev, V = np.linalg.eigh(0.5 * (Hw + Hw.conj().T))
    sgn = np.where(ev >= 0.0, 1.0, -1.0)
    eps = (V * sgn[None, :]) @ V.conj().T
    P_plus = 0.5 * (np.eye(N) + eps)
    P_minus = 0.5 * (np.eye(N) - eps)
    Do = M0 * (np.eye(N) + lat["G5_diag"][:, None] * eps)
    v_plus_idx = np.where(lat["G5_diag"] < 0.0)[0]
    v_minus = V[:, ev < 0.0]
    Q = int(round(0.5 * np.sum(sgn)))
    return Dw, Hw, P_plus, P_minus, Do, v_plus_idx, v_minus, Q


def constant_flux_su2(lat, m01=1, m23=1):
    """Smooth Abelian-embedded SU(2) constant-flux torus bundle along sigma_3."""
    L = lat["L"]
    w01 = 2.0 * math.pi * m01 / (L[0] * L[1])
    w23 = 2.0 * math.pi * m23 / (L[2] * L[3])
    U = np.zeros((lat["Ne"], 2, 2), complex)
    for eid, (i, j, ku, kneg) in enumerate(lat["edges"]):
        x = [c / 2.0 for c in lat["st"][i]]
        u = [c / 2.0 for c in lat["us"][ku]]
        wrap0 = math.floor((x[0] + u[0]) / L[0])
        wrap2 = math.floor((x[2] + u[2]) / L[2])
        phi01 = w01 * (x[0] + 0.5 * u[0]) * u[1] - wrap0 * (2.0 * math.pi * m01 / L[1]) * (x[1] + u[1])
        phi23 = w23 * (x[2] + 0.5 * u[2]) * u[3] - wrap2 * (2.0 * math.pi * m23 / L[3]) * (x[3] + u[3])
        phi = phi01 + phi23
        U[eid] = math.cos(phi) * I2 + 1j * math.sin(phi) * s3
    return U


lat4 = make_hurwitz((2, 2, 2, 4))
lat6 = make_hurwitz((2, 2, 2, 6))
M0 = 0.45

# ---------------- P1: Exact reflection symmetries on arbitrary SU(2) backgrounds ----------------
rg = np.random.default_rng(3104)
p1_errs = []
for lat, gs in [(lat4, 0.8), (lat6, 0.5)]:
    U = rand_su2(rg, lat["Ne"], gs)
    Ut = reflect_gauge(lat, U)
    R = build_R(lat, use_eta=True)
    R5 = lat["G5_diag"][:, None] * R
    Dw, Hw, Pp, Pm, Do, _, _, _ = overlap_and_seas(lat, U, M0)
    Dw_t, Hw_t, Pp_t, Pm_t, Do_t, _, _, _ = overlap_and_seas(lat, Ut, M0)
    e_dw = np.max(np.abs(R @ Dw.conj().T @ R.conj().T - Dw_t))
    e_hw = np.max(np.abs(R5 @ Hw @ R5.conj().T + Hw_t))
    e_proj = np.max(np.abs(R5 @ Pp @ R5.conj().T - Pm_t))
    e_ov = np.max(np.abs(R @ Do.conj().T @ R.conj().T - Do_t))
    s1_d, ld1 = np.linalg.slogdet(Do / (2.0 * M0))
    s2_d, ld2 = np.linalg.slogdet(Do_t / (2.0 * M0))
    e_det = abs(ld1 - ld2)
    e_phase = abs(s1_d - 1.0) + abs(s2_d - 1.0)
    p1_errs.append((lat["L"], e_dw, e_hw, e_proj, e_ov, e_det, e_phase))

ok_p1 = all(max(x[1], x[2], x[3], x[4]) < 1e-13 and x[5] < 1e-12 and x[6] < 1e-12 for x in p1_errs)
check(
    "P1",
    ok_p1,
    "; ".join(
        f"L={x[0]}: Dw={x[1]:.1e}, Hw={x[2]:.1e}, sea-swap={x[3]:.1e}, Dov={x[4]:.1e}, |dlogdet|={x[5]:.1e}"
        for x in p1_errs
    ),
)

# ---------------- P2: Free massless two-seas Slater identity on (2,2,2,4) and (2,2,2,6) ----------------
p2_res = []
for lat in (lat4, lat6):
    U_free = np.broadcast_to(I2, (lat["Ne"], 2, 2)).copy()
    _, _, _, _, Do, vp_idx, vm, Q = overlap_and_seas(lat, U_free, M0)
    s_ov, ld_ov = np.linalg.slogdet(Do / (2.0 * M0))
    ov_mat = vm[vp_idx, :]  # v_+^dag v_-
    _, ld_sl = np.linalg.slogdet(ov_mat)
    sv = np.linalg.svd(ov_mat, compute_uv=False)
    ld_sv = 2.0 * np.sum(np.log(sv))
    rel_sl = abs(math.expm1(2.0 * ld_sl - ld_ov))
    rel_sv = abs(math.expm1(ld_sv - ld_ov))
    p2_res.append((lat["L"], Q, ld_ov, rel_sl, rel_sv, abs(s_ov - 1.0)))

ok_p2 = all(r[1] == 0 and r[3] < 1e-11 and r[4] < 1e-11 and r[5] < 1e-12 for r in p2_res)
check(
    "P2",
    ok_p2,
    "; ".join(
        f"L={r[0]}: Q={r[1]}, logdet={r[2]:.6f}, rel_err(Slater)={r[3]:.2e}, rel_err(cos^2)={r[4]:.2e}"
        for r in p2_res
    ),
)

# ---------------- P3: Interacting massless two-seas Slater identity in random SU(2) ----------------
p3_res = []
for lat, gs_list in [(lat4, (0.3, 0.8, 1.5)), (lat6, (0.3, 0.8))]:
    for gs in gs_list:
        U = rand_su2(rg, lat["Ne"], gs)
        _, _, _, _, Do, vp_idx, vm, Q = overlap_and_seas(lat, U, M0)
        s_ov, ld_ov = np.linalg.slogdet(Do / (2.0 * M0))
        ov_mat = vm[vp_idx, :]
        _, ld_sl = np.linalg.slogdet(ov_mat)
        rel = abs(math.expm1(2.0 * ld_sl - ld_ov))
        p3_res.append((lat["L"], gs, Q, rel, abs(s_ov - 1.0)))

ok_p3 = all(r[2] == 0 and r[3] < 1e-11 and r[4] < 1e-12 for r in p3_res)
check(
    "P3",
    ok_p3,
    "; ".join(f"L={r[0]} g={r[1]}: Q={r[2]} rel_err={r[3]:.2e}" for r in p3_res),
)

# ---------------- P4: Massive identity and opposite-mass-sign limit M_1 -> +inf ----------------
m_val = 0.2
mu = m_val / (2.0 * M0)
p4a_errs = []
U_int = rand_su2(rg, lat4["Ne"], 0.8)
for label, U in [("free", np.broadcast_to(I2, (lat4["Ne"], 2, 2)).copy()), ("SU(2) g=0.8", U_int)]:
    _, _, _, _, Do, vp_idx, vm, Q = overlap_and_seas(lat4, U, M0)
    Dm = (1.0 - mu) * Do + m_val * np.eye(8 * lat4["Ns"])
    _, ld_m = np.linalg.slogdet(Dm / (2.0 * M0))
    sv = np.linalg.svd(vm[vp_idx, :], compute_uv=False)
    ld_ang = np.sum(np.log(sv ** 2 + (mu ** 2) * (1.0 - sv ** 2)))
    p4a_errs.append((label, abs(math.expm1(ld_ang - ld_m))))

# P4(b): opposite-mass-sign sea |Omega(M_1)> of gamma_5 D_W(+M_1) -> |Omega_+>
_, _, _, _, Do_int, vp_idx, vm_int, _ = overlap_and_seas(lat4, U_int, M0)
_, ld_target = np.linalg.slogdet(Do_int / (2.0 * M0))
m1_diffs = []
for M1 in (10.0, 1e2, 1e4, 1e6):
    Hw_pos = lat4["G5_diag"][:, None] * build_Dw(lat4, U_int, +M1)
    ev1, V1 = np.linalg.eigh(0.5 * (Hw_pos + Hw_pos.conj().T))
    v_pos_M1 = V1[:, ev1 < 0.0]
    _, ld_m1 = np.linalg.slogdet(v_pos_M1.conj().T @ vm_int)
    m1_diffs.append((M1, abs(math.expm1(2.0 * ld_m1 - ld_target))))

monotone = all(m1_diffs[k + 1][1] < m1_diffs[k][1] for k in range(len(m1_diffs) - 1))
c_1e4 = m1_diffs[2][0] * m1_diffs[2][1]
c_1e6 = m1_diffs[3][0] * m1_diffs[3][1]
scaling_ok = abs(c_1e6 - c_1e4) / c_1e6 < 0.01
ok_p4 = all(e < 1e-11 for _, e in p4a_errs) and monotone and m1_diffs[-1][1] < 1e-4 and scaling_ok
check(
    "P4",
    ok_p4,
    "massive rel_err: "
    + ", ".join(f"{l}={e:.2e}" for l, e in p4a_errs)
    + "; M1->+inf rel_diff: "
    + ", ".join(f"{M1:.0e}->{d:.2e}" for M1, d in m1_diffs)
    + f" (M1*diff: {c_1e4:.3f} vs {c_1e6:.3f})",
)

# ---------------- P5: Non-trivial topological sectors Q != 0 ----------------
def bpst_instanton_su2(lat, rho=0.5):
    L = lat["L"]
    xc = np.array([0.75, 0.75, 0.75, 1.75])
    eta_t = np.zeros((3, 4, 4))
    for a in range(3):
        eta_t[a, a, 3] = 1.0
        eta_t[a, 3, a] = -1.0
    eta_t[0, 1, 2] = 1.0; eta_t[0, 2, 1] = -1.0
    eta_t[1, 2, 0] = 1.0; eta_t[1, 0, 2] = -1.0
    eta_t[2, 0, 1] = 1.0; eta_t[2, 1, 0] = -1.0
    U = np.zeros((lat["Ne"], 2, 2), complex)
    for eid, (i, j, ku, kneg) in enumerate(lat["edges"]):
        x = np.array([c / 2.0 for c in lat["st"][i]])
        u = np.array([c / 2.0 for c in lat["us"][ku]])
        dx = (x + 0.5 * u) - xc
        for k in range(4):
            dx[k] = (dx[k] + 0.5 * L[k]) % L[k] - 0.5 * L[k]
        vec = np.einsum("amn,m,n->a", eta_t, u, dx) / (np.dot(dx, dx) + rho * rho)
        th = np.linalg.norm(vec)
        if th < 1e-14:
            U[eid] = I2
        else:
            U[eid] = math.cos(th) * I2 + 1j * math.sin(th) * (vec[0] * s1 + vec[1] * s2 + vec[2] * s3) / th
    return U

p5_rows = []
for name_q, U_q, M0_q, exp_Q in [
    ("const-flux", constant_flux_su2(lat4, m01=1, m23=1), 1.2, 2),
    ("BPST", bpst_instanton_su2(lat4, rho=0.5), 1.0, 1),
]:
    _, _, _, _, Do_q, vp_idx_q, vm_q, Q_q = overlap_and_seas(lat4, U_q, M0_q)
    mu_q = m_val / (2.0 * M0_q)
    ev_do_q = np.linalg.eigvals(Do_q / (2.0 * M0_q))
    n_zero = int(np.sum(np.abs(ev_do_q) < 1e-10))
    det0_abs = abs(np.linalg.det(Do_q / (2.0 * M0_q)))
    Dm_q = (1.0 - mu_q) * Do_q + m_val * np.eye(8 * lat4["Ns"])
    _, ld_mq = np.linalg.slogdet(Dm_q / (2.0 * M0_q))
    sv_q = np.linalg.svd(vm_q[vp_idx_q, :], compute_uv=False)
    ld_halmos = abs(Q_q) * math.log(mu_q) + np.sum(np.log(sv_q ** 2 + (mu_q ** 2) * (1.0 - sv_q ** 2)))
    rel_q = abs(math.expm1(ld_halmos - ld_mq))
    p5_rows.append((name_q, M0_q, Q_q, exp_Q, len(vp_idx_q), vm_q.shape[1], n_zero, det0_abs, rel_q))

ok_p5 = all(
    r[2] == r[3]
    and r[5] == 4 * lat4["Ns"] - r[2]
    and r[6] == abs(r[2])
    and r[7] < 1e-10
    and r[8] < 1e-10
    for r in p5_rows
)
check(
    "P5",
    ok_p5,
    "; ".join(
        f"{r[0]}(M0={r[1]}): Q={r[2]}, dim=({r[4]},{r[5]}), n_zero={r[6]}, |det0|={r[7]:.1e}, Halmos_err={r[8]:.2e}"
        for r in p5_rows
    ),
)

# ---------------- C1: Negative controls that must fail ----------------
R_no_eta = build_R(lat4, use_eta=False)
Dw_c = build_Dw(lat4, U_int, -M0)
Dw_ct = build_Dw(lat4, reflect_gauge(lat4, U_int), -M0)
err_no_eta = np.max(np.abs(R_no_eta @ Dw_c.conj().T @ R_no_eta.conj().T - Dw_ct))

# Same mass sign: |<Omega_-|Omega_->|^2 = 1 != det(D_ov/2M0)
det_ov_int = math.exp(ld_target)
err_same_sign = abs(1.0 - det_ov_int) / det_ov_int

# Flipped sign sgn(H_W) -> -sgn(H_W): replaces D_ov by 2*M0 - D_ov
_, _, Pp_c, Pm_c, Do_c, _, _, _ = overlap_and_seas(lat4, U_int, M0)
Do_flip = 2.0 * M0 * np.eye(8 * lat4["Ns"]) - Do_c
_, ld_flip = np.linalg.slogdet(Do_flip / (2.0 * M0))
err_flip = abs(math.expm1(ld_flip - ld_target))

ok_c1 = err_no_eta > 0.1 and err_same_sign > 0.5 and err_flip > 0.5
check(
    "C1",
    ok_c1,
    f"no-eta Dw err={err_no_eta:.3f}; same-mass-sign rel_err={err_same_sign:.2e}; flipped-sgn rel_err={err_flip:.2e}",
)

print(f"SUMMARY: {6 - len(FAIL)}/6 PASS", flush=True)
print("OVERALL:", "PASS" if not FAIL else "FAIL", flush=True)
sys.exit(1 if FAIL else 0)
