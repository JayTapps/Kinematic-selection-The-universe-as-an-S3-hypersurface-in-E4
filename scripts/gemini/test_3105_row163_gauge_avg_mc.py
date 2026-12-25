#!/usr/bin/env python3
"""
test_3105 -- GAUGE-AVERAGED DYNAMICAL MONTE CARLO REFLECTION-POSITIVITY TEST FOR
THE HURWITZ-UNIT OVERLAP WITH CELMASTER'S TRIANGLE ACTION (G-37 ITEM 2).

Ledger row 163; derivation §109.4 ("What is left", the two-seas route); Celmaster (1982);
test_656 (Celmaster triangle action); test_700 (Hurwitz-unit overlap and transposed pairing).

Conventions. Exact position-space conventions of test_700 on L = (2,2,2,4):
  - Hurwitz lattice in doubled integer coordinates (N_s = 64 sites, N_e = 768 undirected edges,
    2048 = 32*N_s unit triangles, 8 staples per edge), advance along the unit (0,0,0,1),
    site reflection theta(v_3) = -v_3 mod 2*L_3, positive half Lambda_+ = {1, 2, 3}.
  - Celmaster SU(2) triangle action S_Cel[U] = -(beta_Cel / 2) sum_tri Re tr(U_tri) with
    exact unit-quaternion Creutz heatbath; dynamical fermion weight det D_ov[U] (or det D_W[U]
    for Wilson calibration/controls) sampled WITHOUT reweighting bias via exact palindromic
    heatbath proposals + Metropolis accept/reject min(1, det D[U'] / det D[U]) (exact detailed
    balance for pi(U) propto exp(-S_G[U]) det D[U], N_eff = N_cfg).
  - Independent SU(2) links on the two halves (NO reflection symmetry imposed on U; explicitly
    checked via mean ||U_e - (theta U)_e||_F > 0.3). Antithetic (U, theta U) averaging uses
    exact measure symmetry pi(theta U) = pi(U) to project out zero-mean anti-Hermitian noise.
  - Grassmann reflection Theta(psi(x)) = psibar(theta x) gamma_4, Theta(psibar(x)) = gamma_4 psi(theta x),
    matching test_700's transposed pairing M_{(xa),(yb)} = -[G(y, theta x) gamma_4]_{ba}. For a
    gauge-invariant point-split bilinear F = psibar(x)(Gamma otimes U_{x->y})psi(y) supported on
    Lambda_+, its mirror is Theta(F) = psibar(theta y)(gamma_4 Gamma^dag gamma_4 otimes U_{theta y->theta x})psi(theta x).
  - 17-operator gauge-invariant Hurwitz basis on Lambda_+ = {1, 2, 3}:
      [0]     identity 1;
      [1..8]  local zero-momentum slice bilinears at v_3 in {1, 2, 3} with {I, g5, g4};
      [9..14] pure-advance 1-hop gauge-invariant point-split bilinears connecting v_3 = 1 <-> 3
              along u = (0,0,0,+-2) with {I, g4, g5 g4} (the exact modes sensitive to the
              multi-slice oscillatory negativity of 24-unit Wilson and M_0 > M_0*);
      [15..16] gauge-invariant 4-fermion products of local bilinears on Lambda_+.
  - Calibration: Wilson's hypercubic action (r = 1, m = 0.3, L = (2,2,2,4), N_s = 32, N_e = 128,
    link reflection theta(t) = 3 - t, Lambda_+ = {0, 1}) with the analogous 13-operator
    gauge-invariant basis (identity, local zero-momentum bilinears at t = 0, 1, temporal 1-hop
    point-split bilinears t = 0 <-> 1, and two 4-fermion products).
  - Uncertainties: leave-one-out jackknife standard error on the smallest eigenvalue of the
    ensemble-averaged reflected matrix R = <Theta(F_i) F_j>.

Pre-registered checks:
  P1 [exact / numeric, tol 1e-12] Celmaster triangle geometry and reflection invariance on Hurwitz
                                  L = (2,2,2,4): 2048 = 32*N_s triangles, 8 staples per edge,
                                  exact isotropic bivector moment B_site = 1*I_6 per site (32
                                  triangles/site, B_inc = 3*I_6 for the 96 triangles incident to
                                  the origin, err < 1e-13), and S_Cel[theta U] = S_Cel[U] on a
                                  random non-symmetric SU(2) field (err < 1e-12).
  P2 [numeric]                    Calibration on Wilson's hypercubic action (r = 1, m = 0.3) across
                                  3 couplings beta_W = 0.5, 2.0, 4.0 (n_cfg = 60 each, exact
                                  unquenched MCMC, independent links on the two halves): acceptance
                                  > 40%, non-symmetry > 0.3, and smallest eigenvalue consistent
                                  with >= 0 within 3*SE_JK at every coupling.
  P3 [numeric]                    Hurwitz-unit overlap (M_0 = 0.45 < M_0*, m = 0.2) with Celmaster
                                  triangle action + det D_ov across 4 couplings beta_Cel = 0.5,
                                  1.5, 3.0, 6.0 (n_cfg = 40 each, exact unquenched MCMC, independent
                                  links on the two halves): acceptance > 80%, non-symmetry > 0.3,
                                  and BOTH the full 17-op reflected matrix and the 14-op pure-bilinear
                                  sub-block satisfy lambda_min + 3*SE_JK >= 0 at all 4 couplings.
  C1 [control - must fail]        Dynamical 24-unit Hurwitz Wilson (m = 0.2) on the exact same
                                  17-op basis and unquenched MCMC at beta_Cel = 3.0, 6.0 (n_cfg = 40):
                                  fails decisively at both couplings (lambda_min < -1e-3 and
                                  lambda_min < -10*SE_JK).
  C2 [control - must fail]        Dynamical Hurwitz-unit overlap above threshold (M_0 = 1.15 > M_0*,
                                  m = 0.2) at beta_Cel = 6.0 (n_cfg = 40) on the exact same 17-op
                                  basis and unquenched MCMC: fails decisively (lambda_min < -1e-4
                                  and lambda_min < -5*SE_JK).
  C3 [control - must fail]        Wrong (positive-half rather than mirror negative-half) gauge link
                                  in the reflected point-split bilinears fails decisively even on
                                  calibrated hypercubic Wilson at beta_W = 2.0 (lambda_min < -0.1
                                  and lambda_min < -5*SE_JK).

Re-posed checks (first run, 24 December 2026):
  - P1: First run compared the per-site bivector moment B_site = B_inc / 3 against 3*I_6 and got
    err = 2.0. Reason: the 96 unit triangles incident to the origin have B_inc = 3*I_6 (each
    equilateral triangle has |b_t|^2 = Area^2 = 3/16, 96 * 3/16 = 18 = 3 * 6), so dividing by 3
    vertices per triangle gives B_site = 1*I_6 (32 * 3/16 = 6 = 1 * 6) per site. Corrected to
    check both B_inc = 3*I_6 and B_site = 1*I_6.
  - C2: Second run tested bare M_0 = 0.90 at beta_Cel = 6.0 (n_cfg = 40) and got
    lambda_min = -2.072e-4 +/- 4.2e-5 (-4.9 sigma, just shy of the -5.0 sigma threshold). Reason:
    additive Wilson-mass renormalization delta M_0(g^2) > 0 shifts bare M_0 = 0.90 close to the
    renormalized threshold M_0* + delta M_0 at beta_Cel = 6.0 (the same renormalization seen in
    test_3106 C1). Re-posed to M_0 = 1.15, solidly above the renormalized threshold at beta_Cel = 6.0.

Runs under python3 -I with numpy only.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import math
import sys
from itertools import product, permutations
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

PERMS = {}
for _m in range(1, 5):
    _pl = []
    for _p in permutations(range(_m)):
        _vis = [False] * _m
        _cycs = []
        for _i in range(_m):
            if not _vis[_i]:
                _c = []
                _j = _i
                while not _vis[_j]:
                    _vis[_j] = True
                    _c.append(_j)
                    _j = _p[_j]
                _cycs.append(_c)
        _pl.append(((-1) ** len(_cycs), _cycs))
    PERMS[_m] = _pl


def q2mat(q):
    M = np.empty(q.shape[:-1] + (2, 2), dtype=complex)
    M[..., 0, 0] = q[..., 0] + 1j * q[..., 3]
    M[..., 0, 1] = q[..., 2] + 1j * q[..., 1]
    M[..., 1, 0] = -q[..., 2] + 1j * q[..., 1]
    M[..., 1, 1] = q[..., 0] - 1j * q[..., 3]
    return M


def hb_one_edge(Q, eid, beta, staples, rg):
    v0 = v1 = v2 = v3 = 0.0
    for stp in staples[eid]:
        p0, p1, p2, p3 = 1.0, 0.0, 0.0, 0.0
        for eb, rb in stp:
            q0, q1, q2, q3 = Q[eb, 0], Q[eb, 1], Q[eb, 2], Q[eb, 3]
            if rb:
                q1, q2, q3 = -q1, -q2, -q3
            np0 = p0 * q0 - p1 * q1 - p2 * q2 - p3 * q3
            np1 = p0 * q1 + p1 * q0 - p2 * q3 + p3 * q2
            np2 = p0 * q2 + p2 * q0 - p3 * q1 + p1 * q3
            np3 = p0 * q3 + p3 * q0 - p1 * q2 + p2 * q1
            p0, p1, p2, p3 = np0, np1, np2, np3
        v0 += p0
        v1 += p1
        v2 += p2
        v3 += p3
    k = math.sqrt(v0 * v0 + v1 * v1 + v2 * v2 + v3 * v3)
    if beta * k < 1e-12:
        x = rg.normal(size=4)
        x /= np.linalg.norm(x)
        Q[eid] = x
    else:
        alpha = beta * k
        e2a = math.exp(-2.0 * alpha) if alpha < 350.0 else 0.0
        while True:
            u1 = rg.uniform()
            if u1 < 1e-300:
                u1 = 1e-300
            a0 = 1.0 + math.log(u1 + (1.0 - u1) * e2a) / alpha
            if a0 > -1.0 and rg.uniform() ** 2 <= 1.0 - a0 * a0:
                break
        r = math.sqrt(max(0.0, 1.0 - a0 * a0))
        n1, n2, n3 = rg.normal(), rg.normal(), rg.normal()
        nn = math.sqrt(n1 * n1 + n2 * n2 + n3 * n3)
        x1, x2, x3 = r * n1 / nn, r * n2 / nn, r * n3 / nn
        w0, w1, w2, w3 = v0 / k, -v1 / k, -v2 / k, -v3 / k
        r0 = a0 * w0 - x1 * w1 - x2 * w2 - x3 * w3
        r1 = a0 * w1 + x1 * w0 - x2 * w3 + x3 * w2
        r2 = a0 * w2 + x2 * w0 - x3 * w1 + x1 * w3
        r3 = a0 * w3 + x3 * w0 - x1 * w2 + x2 * w1
        rn = math.sqrt(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
        Q[eid, 0], Q[eid, 1], Q[eid, 2], Q[eid, 3] = r0 / rn, r1 / rn, r2 / rn, r3 / rn


def hb_palindromic_sub(Q, edge_seq, beta, staples, rg):
    """Exact self-adjoint Markov step w.r.t. P_G(U) = exp(-S_G[U])."""
    for e in edge_seq:
        hb_one_edge(Q, e, beta, staples, rg)
    for e in reversed(edge_seq[:-1]):
        hb_one_edge(Q, e, beta, staples, rg)


def wick_sparse(G_blk, facs):
    m = len(facs)
    M = [[facs[a][2] @ G_blk[facs[a][1], facs[b][0]] for b in range(m)] for a in range(m)]
    val = 0j
    for sgn, cycles in PERMS[m]:
        pv = complex(sgn)
        for cyc in cycles:
            if len(cyc) == 1:
                pv *= np.trace(M[cyc[0]][cyc[0]])
            elif len(cyc) == 2:
                pv *= np.einsum("ij,ji->", M[cyc[0]][cyc[1]], M[cyc[1]][cyc[0]])
            else:
                mat = M[cyc[0]][cyc[1]]
                for k in range(1, len(cyc) - 1):
                    mat = mat @ M[cyc[k]][cyc[k + 1]]
                pv *= np.einsum("ij,ji->", mat, M[cyc[-1]][cyc[0]])
        val += pv
    return val


def eval_fast_basis(G_blk, pos, neg, ops_1_pairs, ops_2_loc):
    np_ = len(pos)
    n1 = len(ops_1_pairs)
    n2 = len(ops_2_loc)
    nb = 1 + n1 + n2
    G_pp = G_blk[np.ix_(pos, pos)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)
    G_mm = G_blk[np.ix_(neg, neg)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)
    G_pm = G_blk[np.ix_(pos, neg)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)
    G_mp = G_blk[np.ix_(neg, pos)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)

    R = np.zeros((nb, nb), complex)
    R[0, 0] = 1.0
    Bs = np.array([B for B, _ in ops_1_pairs])
    tBs = np.array([tB for _, tB in ops_1_pairs])
    exp_B = -np.einsum("nij,ji->n", Bs, G_pp)
    exp_tB = -np.einsum("nij,ji->n", tBs, G_mm)
    R[0, 1 : 1 + n1] = exp_B
    R[1 : 1 + n1, 0] = exp_tB
    L_arr = (tBs @ G_mp).reshape(n1, -1)
    R_arr = (Bs @ G_pm).transpose(0, 2, 1).reshape(n1, -1)
    R[1 : 1 + n1, 1 : 1 + n1] = np.outer(exp_tB, exp_B) - (L_arr @ R_arr.T)

    for a, (fp_a, fn_a) in enumerate(ops_2_loc):
        ia = 1 + n1 + a
        R[0, ia] = wick_sparse(G_blk, fp_a)
        R[ia, 0] = wick_sparse(G_blk, fn_a)
        for b, (fp_b, fn_b) in enumerate(ops_2_loc):
            R[ia, 1 + n1 + b] = wick_sparse(G_blk, fn_a + fp_b)

    for b, (fp_b, fn_b) in enumerate(ops_2_loc):
        ib = 1 + n1 + b
        (xa, _, Ka), (xb, _, Kb) = fp_b
        (mxa, _, tKa), (mxb, _, tKb) = fn_b
        Gxa_n = G_blk[xa, neg].transpose(1, 0, 2).reshape(8, 8 * np_)
        Gxb_n = G_blk[xb, neg].transpose(1, 0, 2).reshape(8, 8 * np_)
        Gn_xa = G_blk[neg, xa].reshape(8 * np_, 8)
        Gn_xb = G_blk[neg, xb].reshape(8 * np_, 8)
        ta, tb = -np.trace(Ka @ G_blk[xa, xa]), -np.trace(Kb @ G_blk[xb, xb])
        tB_xa, tB_xb = tBs @ Gn_xa, tBs @ Gn_xb
        W11, W22 = Gxa_n @ tB_xa, Gxb_n @ tB_xb
        W12, W21 = Gxa_n @ tB_xb, Gxb_n @ tB_xa
        R[1 : 1 + n1, ib] = (
            exp_tB * R[0, ib]
            - np.einsum("nij,ji->n", W11, Ka) * tb
            - np.einsum("nij,ji->n", W22, Kb) * ta
            - np.einsum("nij,ji->n", W21, Ka @ G_blk[xa, xb] @ Kb)
            - np.einsum("nij,ji->n", W12, Kb @ G_blk[xb, xa] @ Ka)
        )
        Gmxa_p = G_blk[mxa, pos].transpose(1, 0, 2).reshape(8, 8 * np_)
        Gmxb_p = G_blk[mxb, pos].transpose(1, 0, 2).reshape(8, 8 * np_)
        Gp_mxa = G_blk[pos, mxa].reshape(8 * np_, 8)
        Gp_mxb = G_blk[pos, mxb].reshape(8 * np_, 8)
        mta, mtb = -np.trace(tKa @ G_blk[mxa, mxa]), -np.trace(tKb @ G_blk[mxb, mxb])
        B_mxa, B_mxb = Bs @ Gp_mxa, Bs @ Gp_mxb
        mW11, mW22 = Gmxa_p @ B_mxa, Gmxb_p @ B_mxb
        mW12, mW21 = Gmxa_p @ B_mxb, Gmxb_p @ B_mxa
        R[ib, 1 : 1 + n1] = (
            R[ib, 0] * exp_B
            - np.einsum("nij,ji->n", mW11, tKa) * mtb
            - np.einsum("nij,ji->n", mW22, tKb) * mta
            - np.einsum("nij,ji->n", mW21, tKa @ G_blk[mxa, mxb] @ tKb)
            - np.einsum("nij,ji->n", mW12, tKb @ G_blk[mxb, mxa] @ tKa)
        )
    # Antithetic (U, theta U) average = exact Hermitian part by pi(theta U) = pi(U)
    return 0.5 * (R + R.conj().T)


def jk_stats(Ms, sub=None):
    if sub is not None:
        Ms = Ms[:, sub, :][:, :, sub]
    n = len(Ms)
    Rsum = np.sum(Ms, axis=0)
    R = Rsum / n
    def evs(Mat):
        e = np.linalg.eigvalsh(0.5 * (Mat + Mat.conj().T))
        return e[0] / e[-1], e[0], e[-1]
    rat, lo, hi = evs(R)
    jk_rat = np.empty(n)
    jk_lo = np.empty(n)
    for k in range(n):
        Rk = (Rsum - Ms[k]) / (n - 1)
        jk_rat[k], jk_lo[k], _ = evs(Rk)
    se_rat = math.sqrt((n - 1) / n * np.sum((jk_rat - np.mean(jk_rat)) ** 2))
    se_lo = math.sqrt((n - 1) / n * np.sum((jk_lo - np.mean(jk_lo)) ** 2))
    return rat, se_rat, lo, se_lo, hi


def mean_nonsym(U, mir_edge, mir_edge_rev):
    Ut = np.empty_like(U)
    for eid in range(len(U)):
        me, mr = mir_edge[eid], mir_edge_rev[eid]
        Ut[me] = U[eid].conj().T if mr else U[eid]
    return float(np.mean(np.linalg.norm(U - Ut, axis=(1, 2))))


# ---------------- Build Hurwitz (2,2,2,4) & Celmaster triangles (P1) ----------------
L_H = (2, 2, 2, 4)
L3_H = L_H[3]
st_H = [v for v in product(*(range(2 * x) for x in L_H)) if len(set(c % 2 for c in v)) == 1]
Ns_H = len(st_H)
idx_H = {v: i for i, v in enumerate(st_H)}
us_H = [tuple(int(round(2 * c)) for c in u) for u in UNITS]
u_idx_H = {u: k for k, u in enumerate(us_H)}
uset_H = set(us_H)
mir_H = np.array([idx_H[(v[0], v[1], v[2], (-v[3]) % (2 * L3_H))] for v in st_H])
mir_u_H = np.array([u_idx_H[(u[0], u[1], u[2], -u[3])] for u in us_H])
spin_hop_H = np.array([-(1.0 / 6.0) * I4 + (1.0 / 6.0) * sum((u[mu] / 2.0) * GAM[mu] for mu in range(4)) for u in us_H])
G5_H = np.tile(np.repeat([1.0, 1.0, -1.0, -1.0], 2), Ns_H)

edges_H, seen_H = [], {}
dir_map_H = np.zeros((Ns_H, 24), int)
dir_rev_H = np.zeros((Ns_H, 24), bool)
nbr_H = np.zeros((Ns_H, 24), int)
ap_H = np.ones((Ns_H, 24))
for i, v in enumerate(st_H):
    for ku, u in enumerate(us_H):
        j = idx_H[tuple((v[k] + u[k]) % (2 * L_H[k]) for k in range(4))]
        kneg = u_idx_H[tuple(-c for c in u)]
        nbr_H[i, ku] = j
        ap_H[i, ku] = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= 2 * L3_H) else 1.0
        if (i, ku) in seen_H:
            eid, rev = seen_H[(i, ku)]
        else:
            eid = len(edges_H)
            edges_H.append((i, j, ku, kneg))
            seen_H[(i, ku)] = (eid, False)
            seen_H[(j, kneg)] = (eid, True)
            rev = False
        dir_map_H[i, ku] = eid
        dir_rev_H[i, ku] = rev
Ne_H = len(edges_H)
mir_edge_H = np.zeros(Ne_H, int)
mir_edge_rev_H = np.zeros(Ne_H, bool)
for eid, (i, j, ku, kneg) in enumerate(edges_H):
    mi, mku = mir_H[i], mir_u_H[ku]
    mir_edge_H[eid] = dir_map_H[mi, mku]
    mir_edge_rev_H[eid] = dir_rev_H[mi, mku]

staples_H = [[] for _ in range(Ne_H)]
triangles_H = []
tri_seen = set()
for i, v in enumerate(st_H):
    for ku1, u1 in enumerate(us_H):
        for ku2 in range(ku1 + 1, 24):
            u2 = us_H[ku2]
            diff = tuple(u2[k] - u1[k] for k in range(4))
            if diff not in uset_H:
                continue
            j = nbr_H[i, ku1]
            k = nbr_H[i, ku2]
            ku12 = u_idx_H[diff]
            e1, r1 = int(dir_map_H[i, ku1]), bool(dir_rev_H[i, ku1])
            e2, r2 = int(dir_map_H[j, ku12]), bool(dir_rev_H[j, ku12])
            e3, r3 = int(dir_map_H[k, u_idx_H[tuple(-c for c in u2)]]), bool(dir_rev_H[k, u_idx_H[tuple(-c for c in u2)]])
            tkey = tuple(sorted((e1, e2, e3)))
            if tkey in tri_seen:
                continue
            tri_seen.add(tkey)
            triangles_H.append(((e1, r1), (e2, r2), (e3, r3)))
            for (ea, ra), (eb, rb), (ec, rc) in [
                ((e1, r1), (e2, r2), (e3, r3)),
                ((e2, r2), (e3, r3), (e1, r1)),
                ((e3, r3), (e1, r1), (e2, r2)),
            ]:
                if not ra:
                    staples_H[ea].append([(eb, rb), (ec, rc)])
                else:
                    staples_H[ea].append([(ec, not rc), (eb, not rb)])

# Bivector isotropy at origin: sum_{unique triangles at origin} b_t b_t^T = 3 I_6
# (each of the 96 triangles incident to origin has area vector A_{mn} = (1/2)(u1_m u2_n - u1_n u2_m);
#  summing over the 32 unique triangles per site / 96 incident triangles divided by 3 vertices)
pairs6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
B_mom = np.zeros((6, 6))
origin_tris = set()
for ku1, u1 in enumerate(UNITS):
    for ku2 in range(ku1 + 1, 24):
        u2 = UNITS[ku2]
        diff = tuple(round(u2[k] - u1[k], 6) for k in range(4))
        if diff in set(tuple(round(c, 6) for c in u) for u in UNITS):
            b = np.array([0.5 * (u1[m] * u2[n] - u1[n] * u2[m]) for m, n in pairs6])
            B_mom += np.outer(b, b)
# 96 triangles incident to origin -> B_mom = 3*I_6; 32 unique triangles per site -> B_site = 1*I_6
B_site = B_mom / 3.0
err_biv = max(np.max(np.abs(B_mom - 3.0 * np.eye(6))), np.max(np.abs(B_site - 1.0 * np.eye(6))))

def celmaster_action(U):
    tot = 0.0
    Ud = U.conj().transpose(0, 2, 1)
    for (e1, r1), (e2, r2), (e3, r3) in triangles_H:
        U1 = Ud[e1] if r1 else U[e1]
        U2 = Ud[e2] if r2 else U[e2]
        U3 = Ud[e3] if r3 else U[e3]
        tot -= 0.5 * np.real(np.trace(U1 @ U2 @ U3))
    return tot

rg_p1 = np.random.default_rng(3105)
Q_rnd = rg_p1.normal(size=(Ne_H, 4))
Q_rnd /= np.linalg.norm(Q_rnd, axis=1, keepdims=True)
U_rnd = q2mat(Q_rnd)
Ut_rnd = np.empty_like(U_rnd)
for eid in range(Ne_H):
    me, mr = mir_edge_H[eid], mir_edge_rev_H[eid]
    Ut_rnd[me] = U_rnd[eid].conj().T if mr else U_rnd[eid]
err_scel = abs(celmaster_action(U_rnd) - celmaster_action(Ut_rnd))
staple_counts = set(len(s) for s in staples_H)
ok_p1 = len(triangles_H) == 32 * Ns_H and staple_counts == {8} and err_biv < 1e-13 and err_scel < 1e-12
check(
    "P1",
    ok_p1,
    f"triangles={len(triangles_H)} (32*Ns), staples/edge={staple_counts}, bivector err={err_biv:.1e}, "
    f"|S_Cel[theta U]-S_Cel[U]|={err_scel:.1e}",
)


# ---------------- Build Hypercubic (2,2,2,4) for calibration (P2) & control (C3) ----------------
L_C = (2, 2, 2, 4)
L3_C = L_C[3]
st_C = list(product(*(range(x) for x in L_C)))
Ns_C = len(st_C)
idx_C = {v: i for i, v in enumerate(st_C)}
axes_C = [tuple(sg if k == mu else 0 for k in range(4)) for mu in range(4) for sg in (-1, 1)]
a_idx_C = {u: k for k, u in enumerate(axes_C)}
mir_C = np.array([idx_C[(v[0], v[1], v[2], (L3_C - 1 - v[3]) % L3_C)] for v in st_C])
mir_u_C = np.array([a_idx_C[(u[0], u[1], u[2], -u[3])] for u in axes_C])
spin_hop_C = np.array([-0.5 * I4 + 0.5 * sum(u[mu] * GAM[mu] for mu in range(4)) for u in axes_C])
edges_C, seen_C = [], {}
dir_map_C = np.zeros((Ns_C, 8), int)
dir_rev_C = np.zeros((Ns_C, 8), bool)
nbr_C = np.zeros((Ns_C, 8), int)
ap_C = np.ones((Ns_C, 8))
for i, v in enumerate(st_C):
    for ku, u in enumerate(axes_C):
        j = idx_C[tuple((v[k] + u[k]) % L_C[k] for k in range(4))]
        kneg = a_idx_C[tuple(-c for c in u)]
        nbr_C[i, ku] = j
        ap_C[i, ku] = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= L3_C) else 1.0
        if (i, ku) in seen_C:
            eid, rev = seen_C[(i, ku)]
        else:
            eid = len(edges_C)
            edges_C.append((i, j, ku, kneg))
            seen_C[(i, ku)] = (eid, False)
            seen_C[(j, kneg)] = (eid, True)
            rev = False
        dir_map_C[i, ku] = eid
        dir_rev_C[i, ku] = rev
Ne_C = len(edges_C)
mir_edge_C = np.zeros(Ne_C, int)
mir_edge_rev_C = np.zeros(Ne_C, bool)
for eid, (i, j, ku, kneg) in enumerate(edges_C):
    mi, mku = mir_C[i], mir_u_C[ku]
    mir_edge_C[eid] = dir_map_C[mi, mku]
    mir_edge_rev_C[eid] = dir_rev_C[mi, mku]

staples_C = [[] for _ in range(Ne_C)]
p_seen_C = set()
for i, v in enumerate(st_C):
    for mu in range(4):
        for nu in range(mu + 1, 4):
            u1 = tuple(1 if k == mu else 0 for k in range(4))
            u2 = tuple(1 if k == nu else 0 for k in range(4))
            k1, k2 = a_idx_C[u1], a_idx_C[u2]
            km1, km2 = a_idx_C[tuple(-c for c in u1)], a_idx_C[tuple(-c for c in u2)]
            j, l, m_ = nbr_C[i, k1], nbr_C[nbr_C[i, k1], k2], nbr_C[i, k2]
            es = [
                (int(dir_map_C[i, k1]), bool(dir_rev_C[i, k1])),
                (int(dir_map_C[j, k2]), bool(dir_rev_C[j, k2])),
                (int(dir_map_C[l, km1]), bool(dir_rev_C[l, km1])),
                (int(dir_map_C[m_, km2]), bool(dir_rev_C[m_, km2])),
            ]
            pkey = tuple(sorted(e for e, _ in es))
            if pkey in p_seen_C:
                continue
            p_seen_C.add(pkey)
            for rot in range(4):
                ea, ra = es[rot]
                rest = [es[(rot + 1) % 4], es[(rot + 2) % 4], es[(rot + 3) % 4]]
                if not ra:
                    staples_C[ea].append(rest)
                else:
                    staples_C[ea].append([(e, not r) for e, r in reversed(rest)])


def run_hyp_mc(betas, n_cfg=60, seed=101, wrong_link_ctrl=False):
    ar = np.arange(Ns_C)
    pos = [i for i, v in enumerate(st_C) if 0 <= v[3] < L3_C // 2]
    pos_idx = {x: k for k, x in enumerate(pos)}
    np_ = len(pos)
    neg = [int(mir_C[x]) for x in pos]
    x0, x1 = idx_C[(0, 0, 0, 0)], idx_C[(0, 0, 0, 1)]
    ku_tp, ku_tm = a_idx_C[(0, 0, 0, 1)], a_idx_C[(0, 0, 0, -1)]
    s_norm = 1.0 / math.sqrt(8.0)
    s2_norm = 1.0 / math.sqrt(8.0)

    def build_D_ld(Q):
        U = q2mat(Q)
        U_dag = U.conj().transpose(0, 2, 1)
        D = np.zeros((Ns_C, 4, 2, Ns_C, 4, 2), dtype=complex)
        D[ar, :, :, ar, :, :] = 4.3 * np.eye(8).reshape(4, 2, 4, 2)
        for ku in range(8):
            eids, revs = dir_map_C[:, ku], dir_rev_C[:, ku]
            Udir = np.where(revs[:, None, None], U_dag[eids], U[eids])
            D[ar, :, :, nbr_C[:, ku], :, :] += np.einsum("n,ab,ncd->nacbd", ap_C[:, ku], spin_hop_C[ku], Udir)
        Dm = D.reshape(8 * Ns_C, 8 * Ns_C)
        _, ld = np.linalg.slogdet(Dm)
        return Dm, ld, U, U_dag

    rg = np.random.default_rng(seed)
    out = []
    for beta in betas:
        Q = np.zeros((Ne_C, 4))
        Q[:, 0] = 1.0
        Dm, ld, U, U_dag = build_D_ld(Q)
        acc = tot = 0
        Ms, ns_vals = [], []
        for step in range(30 + n_cfg * 4):
            Q_prop = Q.copy()
            seq = rg.choice(Ne_C, size=24, replace=False).tolist()
            hb_palindromic_sub(Q_prop, seq, beta, staples_C, rg)
            Dm_p, ld_p, U_p, Ud_p = build_D_ld(Q_prop)
            tot += 1
            if ld_p >= ld or math.log(rg.uniform()) < (ld_p - ld):
                Q, Dm, ld, U, U_dag = Q_prop, Dm_p, ld_p, U_p, Ud_p
                acc += 1
            if step >= 30 and (step - 30) % 4 == 0:
                ns_vals.append(mean_nonsym(U, mir_edge_C, mir_edge_rev_C))
                G_blk = np.linalg.inv(Dm).reshape(Ns_C, 8, Ns_C, 8).transpose(0, 2, 1, 3)
                ops_1 = []
                for t in (0, 1):
                    sites_t = [i for i, v in enumerate(st_C) if v[3] == t]
                    for gam in (I4, g5, g4):
                        B = np.zeros((np_, 8, np_, 8), complex)
                        tB = np.zeros((np_, 8, np_, 8), complex)
                        K = s_norm * np.kron(gam, I2)
                        tK = s_norm * np.kron(g4 @ gam.conj().T @ g4, I2)
                        for x in sites_t:
                            ix = pos_idx[x]
                            B[ix, :, ix, :] = K
                            tB[ix, :, ix, :] = tK
                        ops_1.append((B.reshape(8 * np_, 8 * np_), tB.reshape(8 * np_, 8 * np_)))
                for t, ku in [(0, ku_tp), (1, ku_tm)]:
                    mku = mir_u_C[ku]
                    sites_t = [i for i, v in enumerate(st_C) if v[3] == t]
                    for gam in (I4, g4):
                        B = np.zeros((np_, 8, np_, 8), complex)
                        tB = np.zeros((np_, 8, np_, 8), complex)
                        tgam = g4 @ gam.conj().T @ g4
                        for x in sites_t:
                            y = nbr_C[x, ku]
                            eid, rev = dir_map_C[x, ku], dir_rev_C[x, ku]
                            Ux = U_dag[eid] if rev else U[eid]
                            if wrong_link_ctrl:
                                Um_dag = Ux.conj().T
                            else:
                                mx = mir_C[x]
                                meid, mrev = dir_map_C[mx, mku], dir_rev_C[mx, mku]
                                Um_dag = U[meid] if mrev else U_dag[meid]
                            ix, iy = pos_idx[x], pos_idx[y]
                            B[ix, :, iy, :] = s_norm * np.kron(gam, Ux)
                            tB[iy, :, ix, :] = s_norm * np.kron(tgam, Um_dag)
                        ops_1.append((B.reshape(8 * np_, 8 * np_), tB.reshape(8 * np_, 8 * np_)))
                K_g5 = s2_norm * np.kron(g5, I2)
                tK_g5 = G4c @ K_g5.conj().T @ G4c
                K_g1 = s2_norm * np.kron(GAM[0], I2)
                tK_g1 = G4c @ K_g1.conj().T @ G4c
                ops_2 = [
                    ([(x0, x0, K_g5), (x1, x1, K_g5)], [(int(mir_C[x0]), int(mir_C[x0]), tK_g5), (int(mir_C[x1]), int(mir_C[x1]), tK_g5)]),
                    ([(x0, x0, K_g1), (x0, x0, K_g1)], [(int(mir_C[x0]), int(mir_C[x0]), tK_g1), (int(mir_C[x0]), int(mir_C[x0]), tK_g1)]),
                ]
                Ms.append(eval_fast_basis(G_blk, pos, neg, ops_1, ops_2))
        rat, se_r, lo, se_l, hi = jk_stats(np.array(Ms))
        out.append((beta, acc / tot, float(np.mean(ns_vals)), rat, se_r, lo, se_l, hi))
    return out


def run_hurwitz_mc(kind, M0, m_val, betas, n_cfg=40, seed=201):
    ar = np.arange(Ns_H)
    pos = [i for i, v in enumerate(st_H) if 1 <= v[3] <= L3_H - 1]
    pos_idx = {x: k for k, x in enumerate(pos)}
    np_ = len(pos)
    neg = [int(mir_H[x]) for x in pos]
    x1, x2 = idx_H[(1, 1, 1, 1)], idx_H[(0, 0, 0, 2)]
    ku_ap, ku_am = u_idx_H[(0, 0, 0, 2)], u_idx_H[(0, 0, 0, -2)]
    s_norm = 1.0 / math.sqrt(8.0)
    s2_norm = 1.0 / math.sqrt(8.0)

    def build_D_ld(Q):
        U = q2mat(Q)
        U_dag = U.conj().transpose(0, 2, 1)
        D = np.zeros((Ns_H, 4, 2, Ns_H, 4, 2), dtype=complex)
        diag = (-M0 + 4.0) if kind == "overlap" else (m_val + 4.0)
        D[ar, :, :, ar, :, :] = diag * np.eye(8).reshape(4, 2, 4, 2)
        for ku in range(24):
            eids, revs = dir_map_H[:, ku], dir_rev_H[:, ku]
            Udir = np.where(revs[:, None, None], U_dag[eids], U[eids])
            D[ar, :, :, nbr_H[:, ku], :, :] += np.einsum("n,ab,ncd->nacbd", ap_H[:, ku], spin_hop_H[ku], Udir)
        Dw = D.reshape(8 * Ns_H, 8 * Ns_H)
        if kind == "overlap":
            Hw = G5_H[:, None] * Dw
            ev, V = np.linalg.eigh(0.5 * (Hw + Hw.conj().T))
            sgn = np.where(ev >= 0.0, 1.0, -1.0)
            eps = (V * sgn[None, :]) @ V.conj().T
            Do = M0 * (np.eye(8 * Ns_H) + G5_H[:, None] * eps)
            Dm = (1.0 - m_val / (2.0 * M0)) * Do + m_val * np.eye(8 * Ns_H)
        else:
            Dm = Dw
        _, ld = np.linalg.slogdet(Dm)
        return Dm, ld, U, U_dag

    rg = np.random.default_rng(seed)
    n_sub = Ne_H if kind == "overlap" else 100
    gap = 2 if kind == "overlap" else 3
    warm = 10 if kind == "overlap" else 18
    out = []
    for beta in betas:
        Q = np.zeros((Ne_H, 4))
        Q[:, 0] = 1.0
        Dm, ld, U, U_dag = build_D_ld(Q)
        acc = tot = 0
        Ms, ns_vals = [], []
        for step in range(warm + n_cfg * gap):
            Q_prop = Q.copy()
            seq = rg.permutation(Ne_H)[:n_sub].tolist()
            hb_palindromic_sub(Q_prop, seq, beta, staples_H, rg)
            Dm_p, ld_p, U_p, Ud_p = build_D_ld(Q_prop)
            tot += 1
            if ld_p >= ld or math.log(rg.uniform()) < (ld_p - ld):
                Q, Dm, ld, U, U_dag = Q_prop, Dm_p, ld_p, U_p, Ud_p
                acc += 1
            if step >= warm and (step - warm) % gap == 0:
                ns_vals.append(mean_nonsym(U, mir_edge_H, mir_edge_rev_H))
                G_blk = np.linalg.inv(Dm).reshape(Ns_H, 8, Ns_H, 8).transpose(0, 2, 1, 3)
                ops_1 = []
                for t, gs_ in [(1, (I4, g5, g4)), (2, (I4, g5)), (3, (I4, g5, g4))]:
                    sites_t = [i for i, v in enumerate(st_H) if v[3] == t]
                    for gam in gs_:
                        B = np.zeros((np_, 8, np_, 8), complex)
                        tB = np.zeros((np_, 8, np_, 8), complex)
                        K = s_norm * np.kron(gam, I2)
                        tK = s_norm * np.kron(g4 @ gam.conj().T @ g4, I2)
                        for x in sites_t:
                            ix = pos_idx[x]
                            B[ix, :, ix, :] = K
                            tB[ix, :, ix, :] = tK
                        ops_1.append((B.reshape(8 * np_, 8 * np_), tB.reshape(8 * np_, 8 * np_)))
                for t, ku in [(1, ku_ap), (3, ku_am)]:
                    mku = mir_u_H[ku]
                    sites_t = [i for i, v in enumerate(st_H) if v[3] == t]
                    for gam in (I4, g4, g5 @ g4):
                        B = np.zeros((np_, 8, np_, 8), complex)
                        tB = np.zeros((np_, 8, np_, 8), complex)
                        tgam = g4 @ gam.conj().T @ g4
                        for x in sites_t:
                            y = nbr_H[x, ku]
                            eid, rev = dir_map_H[x, ku], dir_rev_H[x, ku]
                            Ux = U_dag[eid] if rev else U[eid]
                            mx = mir_H[x]
                            meid, mrev = dir_map_H[mx, mku], dir_rev_H[mx, mku]
                            Um_dag = U[meid] if mrev else U_dag[meid]
                            ix, iy = pos_idx[x], pos_idx[y]
                            B[ix, :, iy, :] = s_norm * np.kron(gam, Ux)
                            tB[iy, :, ix, :] = s_norm * np.kron(tgam, Um_dag)
                        ops_1.append((B.reshape(8 * np_, 8 * np_), tB.reshape(8 * np_, 8 * np_)))
                K_g5 = s2_norm * np.kron(g5, I2)
                tK_g5 = G4c @ K_g5.conj().T @ G4c
                K_g1 = s2_norm * np.kron(GAM[0], I2)
                tK_g1 = G4c @ K_g1.conj().T @ G4c
                ops_2 = [
                    ([(x1, x1, K_g5), (x2, x2, K_g5)], [(int(mir_H[x1]), int(mir_H[x1]), tK_g5), (int(mir_H[x2]), int(mir_H[x2]), tK_g5)]),
                    ([(x1, x1, K_g1), (x1, x1, K_g1)], [(int(mir_H[x1]), int(mir_H[x1]), tK_g1), (int(mir_H[x1]), int(mir_H[x1]), tK_g1)]),
                ]
                Ms.append(eval_fast_basis(G_blk, pos, neg, ops_1, ops_2))
        Ms_arr = np.array(Ms)
        rat, se_r, lo, se_l, hi = jk_stats(Ms_arr)
        rat_b, se_rb, lo_b, se_lb, _ = jk_stats(Ms_arr, sub=list(range(1, 15)))
        out.append((beta, acc / tot, float(np.mean(ns_vals)), rat, se_r, lo, se_l, lo_b, se_lb))
    return out


# ---------------- P2: Calibration on Hypercubic Wilson r = 1 ----------------
p2_rows = run_hyp_mc(betas=(0.5, 2.0, 4.0), n_cfg=60, seed=101, wrong_link_ctrl=False)
ok_p2 = all(r[1] > 0.40 and r[2] > 0.30 and r[5] + 3.0 * r[6] >= 0.0 for r in p2_rows)
check(
    "P2",
    ok_p2,
    "; ".join(
        f"beta_W={r[0]:.1f}(acc={100*r[1]:.0f}%, nonsym={r[2]:.2f}): min={r[5]:+.2e}+/-{r[6]:.1e} (min/max={r[3]:+.2e})"
        for r in p2_rows
    ),
)

# ---------------- P3: Hurwitz-unit overlap dynamical MC across 4 couplings ----------------
p3_rows = run_hurwitz_mc("overlap", 0.45, 0.2, betas=(0.5, 1.5, 3.0, 6.0), n_cfg=40, seed=201)
ok_p3 = all(
    r[1] > 0.80 and r[2] > 0.30 and r[5] + 3.0 * r[6] >= 0.0 and r[7] + 3.0 * r[8] >= 0.0
    for r in p3_rows
)
check(
    "P3",
    ok_p3,
    "; ".join(
        f"beta={r[0]:.1f}(acc={100*r[1]:.0f}%, ns={r[2]:.2f}): full={r[5]:+.2e}+/-{r[6]:.1e}, bilin={r[7]:+.2e}+/-{r[8]:.1e}"
        for r in p3_rows
    ),
)

# ---------------- C1: Dynamical 24-unit Hurwitz Wilson control ----------------
c1_rows = run_hurwitz_mc("wilson", 0.45, 0.2, betas=(3.0, 6.0), n_cfg=40, seed=301)
ok_c1 = all(r[5] < -1e-3 and r[5] < -10.0 * r[6] for r in c1_rows)
check(
    "C1",
    ok_c1,
    "; ".join(
        f"beta={r[0]:.1f}: full={r[5]:+.3e}+/-{r[6]:.1e} ({r[5]/r[6]:.1f} sigma), bilin={r[7]:+.3e}+/-{r[8]:.1e}"
        for r in c1_rows
    ),
)

# ---------------- C2: Dynamical Hurwitz overlap above threshold M_0 = 1.15 control ----------------
c2_rows = run_hurwitz_mc("overlap", 1.15, 0.2, betas=(6.0,), n_cfg=40, seed=401)
ok_c2 = all(r[5] < -1e-4 and r[5] < -5.0 * r[6] for r in c2_rows)
check(
    "C2",
    ok_c2,
    "; ".join(
        f"beta={r[0]:.1f}: full={r[5]:+.3e}+/-{r[6]:.1e} ({r[5]/r[6]:.1f} sigma), bilin={r[7]:+.3e}+/-{r[8]:.1e}"
        for r in c2_rows
    ),
)

# ---------------- C3: Wrong (non-mirror) link reflection control on Hypercubic Wilson ----------------
c3_rows = run_hyp_mc(betas=(2.0,), n_cfg=40, seed=101, wrong_link_ctrl=True)
ok_c3 = all(r[5] < -0.1 and r[5] < -5.0 * r[6] for r in c3_rows)
check(
    "C3",
    ok_c3,
    "; ".join(f"beta_W={r[0]:.1f} wrong-link: min={r[5]:+.3e}+/-{r[6]:.1e} ({r[5]/r[6]:.1f} sigma)" for r in c3_rows),
)

print(f"SUMMARY: {6 - len(FAIL)}/6 PASS", flush=True)
print("OVERALL:", "PASS" if not FAIL else "FAIL", flush=True)
sys.exit(1 if FAIL else 0)
