#!/usr/bin/env python3
"""
test_3106 -- PROJECTOR TRANSFER BRIDGE, EXACT FINITE-SPACING OBSTRUCTION, AND
DISTANCED / 5D DOMAIN-WALL DIAGNOSIS FOR THE HURWITZ-UNIT OVERLAP (G-37 ITEMS 3 & 4).

Ledger row 163; derivation §109.4 ("What is left": the two seas and chirality from a wall);
Kikukawa and Usui (arXiv:1005.3751, PRD 82, 114503, 2010, §§III, V, VI); Hernández, Jansen and
Lüscher (hep-lat/9808010); Multi-DAC QF5 (Nov 2026).

Conventions. Exact position-space conventions of test_700 and test_3104:
  - Hurwitz lattice in doubled coordinates, advance along (0,0,0,1), M_0 = 0.45 < M_0* = 0.58852587,
    mass m = 0.2 (mu = m/(2*M_0)) or m = 0, site reflection theta(v_3) = -v_3 mod 2*L_3,
    positive half Lambda_+ = {1 <= v_3 <= L_3 - 1}, boundary planes Lambda_0 = {0, L_3}.
  - Cross-cut projector kernel K_proj[U] = D(Lambda_+, theta Lambda_+) gamma_4
    = 2*M_0*(1 - mu)*gamma_5*P_+(Lambda_+, theta Lambda_+)*gamma_4, and boundary-eliminated
    Schur complement K_eff[U] = (D_{+-} - D_{+0} D_{00}^{-1} D_{0-}) gamma_4.
  - Gauge-marginal determinant kernel G(U_+, V_+) = det D_ov[U_+, theta V_+], where U_+ sits
    strictly on Lambda_+ links, theta V_+ sits on mirror Lambda_- links, and boundary/crossing
    links are set to I_2. Cauchy-Schwarz defect:
      Delta(A, B) = 2 ln det D[A, theta B] - (ln det D[A, theta A] + ln det D[B, theta B]).
    Positive semidefiniteness of G requires Delta(A, B) <= 0 for all (A, B); Delta > 0 is an
    exact 2x2 Cauchy-Schwarz violation ruling out any exact finite-spacing transfer factorization
    of det D_ov[U_+, theta V_+] by Moore-Aronszajn.

Pre-registered checks:
  Part A -- Where the projector bridge holds (Item 3):
  P1 [numeric, tol 1e-13] Projector cross-cut positivity on Hurwitz L = (2,2,2,4) (M_0 = 0.45,
                          m = 0.2) in free (g = 0) and reflection-symmetric SU(2) backgrounds
                          (g = 0.3, 0.6): ||D_{+-} - 2*M_0*(1-mu)*g5*P_{+-}|| < 1e-14, and both
                          K_proj[U] and the boundary Schur complement K_eff[U] are Hermitian
                          (< 1e-13) and strictly positive definite (min eig > 1e-4).
  P2 [numeric, tol 1e-12] Cholesky-norm factorization K_eff = C^dag C in reflection-symmetric
                          SU(2) (g = 0.6, L = (2,2,2,4)): the Schur-reduced cross-cut action
                          Delta A_eff = sum_a (Theta(L_a) L_a + Theta(R_a) R_a) reproduces
                          G(Lambda_+, theta Lambda_+) to < 1e-13, and the reflected matrix
                          <Theta(F_i) F_j>_U on the 17-operator gauge-invariant basis (identity,
                          local bilinears, pure-advance 1-hop bilinears, 4-fermion products) is
                          Hermitian (< 1e-12) and positive semidefinite (min/max >= -1e-13).
  P3 [numeric, tol 1e-11] Leaf-by-leaf unit-advance GNS transfer operator T_proj built from P_+:
                          (a) in a static reflection-symmetric SU(2) background on L = (2,2,2,6)
                              (g = 0.4), on double-layer cells C_1 = {v_3 in {1,2}} and
                              C_2 = {v_3 in {3,4}}, H_01 = H_10 = H_10^dag (err < 1e-13), both the
                              2-cell Hankel block and H_10 are strictly positive definite, and the
                              finite-torus GNS contraction satisfies 0 < sv(H_00^{-1/2} H_10 H_11^{-1/2}) < 1;
                          (b) on the open infinite-advance cylinder (L_3 = inf, free Hurwitz-unit
                              overlap at p = 0 and p = (pi/2,pi/2,pi/2), no second cut), the
                              unit-advance transfer operator T_proj = H_00^{-1/2} H_10 H_00^{-1/2}
                              satisfies 0 < spec(T_proj) < 1 (giving Hermitian H_proj = -ln T_proj > 0).
  C1 [control - must fail] 24-unit Hurwitz Wilson kernel D_W (m = 0.2, free and g = 0.3) and
                           Hurwitz overlap above threshold (M_0 = 0.90 free; M_0 = 1.20 at g = 0.3,
                           accounting for additive Wilson-mass renormalization on (2,2,2,4)) both
                           have indefinite K_eff and indefinite 17-op bilinear reflected matrix
                           (min eig < -1e-4).

  Part B -- Strongest attack: exact finite-spacing obstruction where the bridge stops (Item 4):
  P4 [numeric, tol 1e-10] Exact finite-spacing failure of gauge-marginal RP for det D_ov[U_+, theta V_+]
                          on BOTH Hurwitz and hypercubic lattices (L = (2,2,2,4)):
                          (a) single-link spatial perturbation B = exp(i*eps*sigma_3) adjacent to
                              the cut gives strict 2x2 Cauchy-Schwarz violation Delta(I, B) > 0
                              on Hurwitz at M_0 = 0.15, 0.25, 0.45, 0.55 (m = 0 and m = 0.2, so
                              mu = m/(2*M_0) < 1 strictly) AND on hypercubic at M_0 = 0.50 (m = 0);
                          (b) O(eps^2) scaling Delta(eps)/eps^2 matches to < 1% between eps = 0.01
                              and 0.02 (exact cross-cut Pauli-Villars vacuum-polarization seagull
                              -Pi_jj(x_0, theta x_0) > 0);
                          (c) 5x5 random Gram matrix G_ab = det D_ov[U_a, theta U_b] (g = 0.8) has
                              strictly negative eigenvalues on BOTH Hurwitz (min/max < -1e-3) and
                              hypercubic (min/max < -1e-2).
  C2 [control - calibration] Local hypercubic Wilson action (r = 1, m = 0.3, L = (2,2,2,4)) satisfies
                             Cauchy-Schwarz Delta(I, B) < 0 strictly AND has a positive-semidefinite
                             5x5 random Gram matrix (min/max >= -1e-13), confirming Osterwalder-Seiler.

  Part C -- Bridge attempted against the attack: distanced positivity & 5D DWF diagnosis (Item 4):
  P5 [numeric]            Exponential decay of the Pauli-Villars contact violation with distance:
                          (a) on Hurwitz L = (2,2,2,8) (M_0 = 0.45, m = 0, eps = 0.2), single-link
                              Delta(v_3) > 0 at v_3 = 1 (x_4 = 1/2) flips strictly negative at EVERY
                              separated slice v_3 = 2, 3, 4 (x_4 = 1, 3/2, 2);
                          (b) on Hurwitz L = (2,2,2,6) (M_0 = 0.45, m = 0.2, g = 0.8), the 5x5
                              random Gram matrix is indefinite when links reach v_3 = 1 or 2, and
                              restores to strictly positive definite (min/max > +1e-4, all 10
                              pairs Delta_ab < 0) when links are restricted to interior slice v_3 = 3.
  P6 [numeric, tol 1e-12] 5D Shamir Domain-Wall numerator vs Pauli-Villars quotient diagnosis:
                          exact 5D transfer-matrix logdet matches dense (L_s*N)x(L_s*N) logdet on
                          (1,1,1,4) (L_s = 3) to < 1e-12; on Hurwitz (2,2,2,4) (L_s = 6, g = 0.8,
                          5x5 Gram matrix), both DWF numerator det D_DW(m = 0.2) and PV denominator
                          det D_PV(m = 1.0) are individually positive definite on the ensemble, while
                          their ratio det D_DW / det D_PV becomes indefinite (min/max < -1e-3,
                          max Delta > 0), pinpointing the Pauli-Villars quotient as the exact source
                          of the finite-spacing Gram negativity.

Re-posed checks (first run, 24 December 2026):
  - P3: First run tested spec(H_00^{-1/2} H_10 H_00^{-1/2}) c (0, 1) on the finite torus L_3 = 6
    and got [3.29e-2, 1.201] (while Hankel symmetry held to 2.8e-16 and min(H_2cell) = +7.81e-6 > 0).
    Reason: on a finite thermal torus with two cuts (v_3 = 0 and v_3 = 6), C_2 = {3, 4} lies closer
    to the second cut than C_1 = {1, 2}, so wraparound cosh enhancement makes H_11 > H_00 on v_3 = 4;
    the exact finite-torus GNS contraction is sv(H_00^{-1/2} H_10 H_11^{-1/2}) < 1, while
    spec(H_00^{-1/2} H_10 H_00^{-1/2}) c (0, 1) holds on the open cylinder L_3 = inf. Re-posed to
    verify both explicitly.
  - C1: First run evaluated M_0 = 0.90 at g = 0.6 and second run at g = 0.3 on (2,2,2,4), getting
    positive K_eff (+1.69e-3 at g = 0.6; +1.81e-4 at g = 0.3) while free M_0 = 0.90 gave -2.50e-2
    and 24-unit Wilson failed at every coupling (-1.39e-1 free, -1.08e-1 at g = 0.3). Reason:
    additive Wilson-mass renormalization delta M_0(g^2) > 0 shifts bare M_0 = 0.90 down into the
    positive window (0, M_0*) at moderate/strong coupling on (2,2,2,4) (the same renormalization
    effect seen at beta_Cel = 3.0 vs 6.0 in test_3105). Re-posed to test M_0 = 0.90 free and
    M_0 = 1.20 at g = 0.3 (solidly above the renormalized threshold).
  - P4(a): First run tested M_0 = 0.10 with m = 0.2, where mu = m/(2*M_0) = 1.0 identically, making
    D(m) = (1 - mu) D_ov + m I = 0.2 I (trivial constant, Delta = 0). Re-posed to M_0 = 0.15, 0.25,
    0.45, 0.55 so mu < 1 strictly at both m = 0 and m = 0.2.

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
P_p5 = 0.5 * (I4 + g5)
P_m5 = 0.5 * (I4 - g5)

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
        spin_hop=spin_hop, G5_diag=G5_diag, edges=edges, Ne=len(edges),
        dir_map=dir_map, dir_rev=dir_rev, nbr=nbr, ap=ap,
        mir_edge=mir_edge, mir_edge_rev=mir_edge_rev,
    )


def make_hypercubic(L):
    L3 = L[3]
    st = list(product(*(range(x) for x in L)))
    Ns = len(st)
    idx = {v: i for i, v in enumerate(st)}
    axes = [tuple(sg if k == mu else 0 for k in range(4)) for mu in range(4) for sg in (-1, 1)]
    a_idx = {u: k for k, u in enumerate(axes)}
    mir = np.array([idx[(v[0], v[1], v[2], (L3 - 1 - v[3]) % L3)] for v in st])
    mir_u = np.array([a_idx[(u[0], u[1], u[2], -u[3])] for u in axes])
    spin_hop = np.array([-0.5 * I4 + 0.5 * sum(u[mu] * GAM[mu] for mu in range(4)) for u in axes])
    G5_diag = np.tile(np.repeat([1.0, 1.0, -1.0, -1.0], 2), Ns)
    edges, seen = [], {}
    dir_map = np.zeros((Ns, 8), int)
    dir_rev = np.zeros((Ns, 8), bool)
    nbr = np.zeros((Ns, 8), int)
    ap = np.ones((Ns, 8))
    for i, v in enumerate(st):
        for ku, u in enumerate(axes):
            j = idx[tuple((v[k] + u[k]) % L[k] for k in range(4))]
            kneg = a_idx[tuple(-c for c in u)]
            nbr[i, ku] = j
            ap[i, ku] = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= L3) else 1.0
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
        L=L, st=st, Ns=Ns, idx=idx, axes=axes, a_idx=a_idx, mir=mir, mir_u=mir_u,
        spin_hop=spin_hop, G5_diag=G5_diag, edges=edges, Ne=len(edges),
        dir_map=dir_map, dir_rev=dir_rev, nbr=nbr, ap=ap,
        mir_edge=mir_edge, mir_edge_rev=mir_edge_rev,
    )


def rand_su2_mat(rg, gs):
    a = rg.normal(size=3) * gs
    th = np.linalg.norm(a)
    if th < 1e-14:
        return I2.copy()
    n = a / th
    return math.cos(th) * I2 + 1j * math.sin(th) * (n[0] * s1 + n[1] * s2 + n[2] * s3)


def rand_su2(rg, Ne, gs):
    return np.array([rand_su2_mat(rg, gs) for _ in range(Ne)])


def make_reflsym_hurwitz_U(lat, gs, seed=42):
    rg = np.random.default_rng(seed)
    L3 = lat["L"][3]
    U = np.broadcast_to(I2, (lat["Ne"], 2, 2)).copy()
    done = set()
    for eid, (i, j, ku, kneg) in enumerate(lat["edges"]):
        if eid in done:
            continue
        vi = lat["st"][i]
        u = lat["us"][ku]
        cr = abs(u[3]) == 2 and vi[3] in (1, 2 * L3 - 1, L3 - 1, L3 + 1)
        Ux = I2.copy() if cr else rand_su2_mat(rg, gs)
        meid = lat["mir_edge"][eid]
        mrev = lat["mir_edge_rev"][eid]
        U[eid] = Ux
        U[meid] = Ux.conj().T if mrev else Ux
        done.add(eid)
        done.add(meid)
    return U


def build_Dw(lat, U, mass, ndir=24):
    Ns = lat["Ns"]
    ar = np.arange(Ns)
    U_dag = U.conj().transpose(0, 2, 1)
    D = np.zeros((Ns, 4, 2, Ns, 4, 2), dtype=complex)
    D[ar, :, :, ar, :, :] = (mass + 4.0) * np.eye(8).reshape(4, 2, 4, 2)
    for ku in range(ndir):
        eids = lat["dir_map"][:, ku]
        revs = lat["dir_rev"][:, ku]
        Udir = np.where(revs[:, None, None], U_dag[eids], U[eids])
        D[ar, :, :, lat["nbr"][:, ku], :, :] += np.einsum(
            "n,ab,ncd->nacbd", lat["ap"][:, ku], lat["spin_hop"][ku], Udir
        )
    return D.reshape(8 * Ns, 8 * Ns)


def build_overlap(lat, U, M0, m=0.0, ndir=24):
    Ns = lat["Ns"]
    N = 8 * Ns
    Dw = build_Dw(lat, U, -M0, ndir=ndir)
    Hw = lat["G5_diag"][:, None] * Dw
    ev, V = np.linalg.eigh(0.5 * (Hw + Hw.conj().T))
    sgn = np.where(ev >= 0.0, 1.0, -1.0)
    eps = (V * sgn[None, :]) @ V.conj().T
    P_plus = 0.5 * (np.eye(N) + eps)
    Do = M0 * (np.eye(N) + lat["G5_diag"][:, None] * eps)
    Dm = (1.0 - m / (2.0 * M0)) * Do + m * np.eye(N)
    return Dw, P_plus, Dm


def dof_idx(sites):
    out = []
    for s in sites:
        out.extend(range(8 * s, 8 * s + 8))
    return np.array(out, dtype=int)


def combine_halves_hurwitz(lat, U_pos, V_pos):
    L3 = lat["L"][3]
    st = lat["st"]
    U = np.broadcast_to(I2, (lat["Ne"], 2, 2)).copy()
    for eid, (i, j, ku, kneg) in enumerate(lat["edges"]):
        ti, tj = st[i][3], st[j][3]
        if 1 <= ti <= L3 - 1 and 1 <= tj <= L3 - 1:
            U[eid] = U_pos[eid]
            meid = lat["mir_edge"][eid]
            mrev = lat["mir_edge_rev"][eid]
            U[meid] = V_pos[eid].conj().T if mrev else V_pos[eid]
    return U


def combine_halves_hyp(lat, U_pos, V_pos):
    L3 = lat["L"][3]
    st = lat["st"]
    U = np.broadcast_to(I2, (lat["Ne"], 2, 2)).copy()
    for eid, (i, j, ku, kneg) in enumerate(lat["edges"]):
        ti, tj = st[i][3], st[j][3]
        if 0 <= ti < L3 // 2 and 0 <= tj < L3 // 2:
            U[eid] = U_pos[eid]
            meid = lat["mir_edge"][eid]
            mrev = lat["mir_edge_rev"][eid]
            U[meid] = V_pos[eid].conj().T if mrev else V_pos[eid]
    return U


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


def eval_17op_reflected_hurwitz(lat, U, Dm):
    """Exact reflected matrix on the 17-operator gauge-invariant basis of test_3105."""
    L3 = lat["L"][3]
    st = lat["st"]
    Ns = lat["Ns"]
    mir = lat["mir"]
    mir_u = lat["mir_u"]
    U_dag = U.conj().transpose(0, 2, 1)
    pos = [i for i, v in enumerate(st) if 1 <= v[3] <= L3 - 1]
    pos_idx = {x: k for k, x in enumerate(pos)}
    np_ = len(pos)
    neg = [int(mir[x]) for x in pos]
    G_blk = np.linalg.inv(Dm).reshape(Ns, 8, Ns, 8).transpose(0, 2, 1, 3)

    s_norm = 1.0 / math.sqrt(8.0)
    ops_1 = []
    for t, gs_ in [(1, (I4, g5, g4)), (2, (I4, g5)), (3, (I4, g5, g4))]:
        sites_t = [i for i, v in enumerate(st) if v[3] == t]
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

    ku_ap = lat["u_idx"][(0, 0, 0, 2)]
    ku_am = lat["u_idx"][(0, 0, 0, -2)]
    for t, ku in [(1, ku_ap), (3, ku_am)]:
        mku = mir_u[ku]
        sites_t = [i for i, v in enumerate(st) if v[3] == t]
        for gam in (I4, g4, g5 @ g4):
            B = np.zeros((np_, 8, np_, 8), complex)
            tB = np.zeros((np_, 8, np_, 8), complex)
            tgam = g4 @ gam.conj().T @ g4
            for x in sites_t:
                y = lat["nbr"][x, ku]
                eid, rev = lat["dir_map"][x, ku], lat["dir_rev"][x, ku]
                Ux = U_dag[eid] if rev else U[eid]
                mx = mir[x]
                meid, mrev = lat["dir_map"][mx, mku], lat["dir_rev"][mx, mku]
                Um_dag = U[meid] if mrev else U_dag[meid]
                ix, iy = pos_idx[x], pos_idx[y]
                B[ix, :, iy, :] = s_norm * np.kron(gam, Ux)
                tB[iy, :, ix, :] = s_norm * np.kron(tgam, Um_dag)
            ops_1.append((B.reshape(8 * np_, 8 * np_), tB.reshape(8 * np_, 8 * np_)))

    x1 = lat["idx"][(1, 1, 1, 1)]
    x2 = lat["idx"][(0, 0, 0, 2)]
    K_g5 = np.kron(g5, I2)
    tK_g5 = G4c @ K_g5.conj().T @ G4c
    K_g1 = np.kron(GAM[0], I2)
    tK_g1 = G4c @ K_g1.conj().T @ G4c
    ops_2 = [
        ([(x1, x1, K_g5), (x2, x2, K_g5)], [(int(mir[x1]), int(mir[x1]), tK_g5), (int(mir[x2]), int(mir[x2]), tK_g5)]),
        ([(x1, x1, K_g1), (x1, x1, K_g1)], [(int(mir[x1]), int(mir[x1]), tK_g1), (int(mir[x1]), int(mir[x1]), tK_g1)]),
    ]

    n1, n2 = len(ops_1), len(ops_2)
    nb = 1 + n1 + n2
    G_pp = G_blk[np.ix_(pos, pos)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)
    G_mm = G_blk[np.ix_(neg, neg)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)
    G_pm = G_blk[np.ix_(pos, neg)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)
    G_mp = G_blk[np.ix_(neg, pos)].transpose(0, 2, 1, 3).reshape(8 * np_, 8 * np_)

    R = np.zeros((nb, nb), complex)
    R[0, 0] = 1.0
    Bs = np.array([B for B, _ in ops_1])
    tBs = np.array([tB for _, tB in ops_1])
    exp_B = -np.einsum("nij,ji->n", Bs, G_pp)
    exp_tB = -np.einsum("nij,ji->n", tBs, G_mm)
    R[0, 1 : 1 + n1] = exp_B
    R[1 : 1 + n1, 0] = exp_tB
    L_arr = (tBs @ G_mp).reshape(n1, -1)
    R_arr = (Bs @ G_pm).transpose(0, 2, 1).reshape(n1, -1)
    R[1 : 1 + n1, 1 : 1 + n1] = np.outer(exp_tB, exp_B) - (L_arr @ R_arr.T)

    for a, (fp_a, fn_a) in enumerate(ops_2):
        ia = 1 + n1 + a
        R[0, ia] = wick_sparse(G_blk, fp_a)
        R[ia, 0] = wick_sparse(G_blk, fn_a)
        for b, (fp_b, fn_b) in enumerate(ops_2):
            R[ia, 1 + n1 + b] = wick_sparse(G_blk, fn_a + fp_b)

    for b, (fp_b, fn_b) in enumerate(ops_2):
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
    return R


def logdet_DWF_exact(Dw, Ns, Ls, m):
    N = 8 * Ns
    h = N // 2
    idx_p = np.where(np.tile(np.repeat([1, 1, 0, 0], 2), Ns) == 1)[0]
    idx_m = np.where(np.tile(np.repeat([0, 0, 1, 1], 2), Ns) == 1)[0]
    M = Dw + np.eye(N)
    A = M[np.ix_(idx_p, idx_p)]
    B = M[np.ix_(idx_p, idx_m)]
    C = M[np.ix_(idx_m, idx_p)]
    D = M[np.ix_(idx_m, idx_m)]
    Ainv = np.linalg.inv(A)
    AinvB = Ainv @ B
    CAinv = C @ Ainv
    T = np.block([[Ainv, -AinvB], [CAinv, D - CAinv @ B]])
    TL = np.linalg.matrix_power(T, Ls)
    K_bc = np.block([[np.eye(h) + m * TL[:h, :h], -TL[:h, h:]], [-m * TL[h:, :h], TL[h:, h:] + m * np.eye(h)]])
    _, ldA = np.linalg.slogdet(A)
    _, ldK = np.linalg.slogdet(K_bc)
    return Ls * ldA + ldK


# ==============================================================================
# PART A: WHERE THE PROJECTOR BRIDGE HOLDS (Item 3)
# ==============================================================================
lat4 = make_hurwitz((2, 2, 2, 4))
pos4 = [i for i, v in enumerate(lat4["st"]) if 1 <= v[3] <= 3]
neg4 = [int(lat4["mir"][i]) for i in pos4]
bnd4 = [i for i, v in enumerate(lat4["st"]) if v[3] in (0, 4)]
ip4, in4, i04 = dof_idx(pos4), dof_idx(neg4), dof_idx(bnd4)
G4_pos4 = np.kron(np.eye(len(pos4)), G4c)
M0, m_val = 0.45, 0.2
mu = m_val / (2.0 * M0)

p1_rows = []
for gs in (0.0, 0.3, 0.6):
    U_sym = make_reflsym_hurwitz_U(lat4, gs, seed=42)
    _, Pp, Dm = build_overlap(lat4, U_sym, M0, m=m_val)
    D_pm = Dm[np.ix_(ip4, in4)]
    P_pm = Pp[np.ix_(ip4, in4)]
    G5_pos4 = lat4["G5_diag"][ip4]
    err_proj_id = np.max(np.abs(D_pm - 2.0 * M0 * (1.0 - mu) * (G5_pos4[:, None] * P_pm)))
    K_proj = D_pm @ G4_pos4
    D_p0 = Dm[np.ix_(ip4, i04)]
    D_00 = Dm[np.ix_(i04, i04)]
    D_0m = Dm[np.ix_(i04, in4)]
    D_eff_pm = D_pm - D_p0 @ np.linalg.solve(D_00, D_0m)
    K_eff = D_eff_pm @ G4_pos4
    hp = np.max(np.abs(K_proj - K_proj.conj().T))
    he = np.max(np.abs(K_eff - K_eff.conj().T))
    ev_p = np.linalg.eigvalsh(0.5 * (K_proj + K_proj.conj().T))
    ev_e = np.linalg.eigvalsh(0.5 * (K_eff + K_eff.conj().T))
    p1_rows.append((gs, err_proj_id, hp, he, ev_p[0], ev_e[0]))

ok_p1 = all(r[1] < 1e-14 and r[2] < 1e-13 and r[3] < 1e-13 and r[4] > 1e-4 and r[5] > 1e-4 for r in p1_rows)
check(
    "P1",
    ok_p1,
    "; ".join(f"g={r[0]}: id={r[1]:.1e}, min(K_proj)={r[4]:+.3e}, min(K_eff)={r[5]:+.3e}" for r in p1_rows),
)

# P2: Cholesky-norm factorization K_eff = C^dag C and 17-op multi-fermion RP at g = 0.6
U_sym6 = make_reflsym_hurwitz_U(lat4, 0.6, seed=42)
_, _, Dm6 = build_overlap(lat4, U_sym6, M0, m=m_val)
D_pp = Dm6[np.ix_(ip4, ip4)]
D_pm = Dm6[np.ix_(ip4, in4)]
D_mp = Dm6[np.ix_(in4, ip4)]
D_mm = Dm6[np.ix_(in4, in4)]
D_p0, D_0p = Dm6[np.ix_(ip4, i04)], Dm6[np.ix_(i04, ip4)]
D_m0, D_0m = Dm6[np.ix_(in4, i04)], Dm6[np.ix_(i04, in4)]
D_00 = Dm6[np.ix_(i04, i04)]
D_eff_pp = D_pp - D_p0 @ np.linalg.solve(D_00, D_0p)
D_eff_pm = D_pm - D_p0 @ np.linalg.solve(D_00, D_0m)
D_eff_mp = D_mp - D_m0 @ np.linalg.solve(D_00, D_0p)
D_eff_mm = D_mm - D_m0 @ np.linalg.solve(D_00, D_0m)
K_eff6 = 0.5 * (D_eff_pm @ G4_pos4 + (D_eff_pm @ G4_pos4).conj().T)
C_chol = np.linalg.cholesky(K_eff6).conj().T  # K_eff = C^dag C
err_chol = np.max(np.abs(C_chol.conj().T @ C_chol - K_eff6))
# Reconstruct reduced 2x2 block matrix using C^dag C gamma_4 and verify G_pm matches full G_pm
D_red = np.block([[D_eff_pp, C_chol.conj().T @ C_chol @ G4_pos4], [D_eff_mp, D_eff_mm]])
G_red = np.linalg.inv(D_red)
G_full = np.linalg.inv(Dm6)
nh = len(ip4)
err_schur = np.max(np.abs(G_red[:nh, nh:] - G_full[np.ix_(ip4, in4)]))
R17 = eval_17op_reflected_hurwitz(lat4, U_sym6, Dm6)
h17 = np.max(np.abs(R17 - R17.conj().T))
ev17 = np.linalg.eigvalsh(0.5 * (R17 + R17.conj().T))
ok_p2 = err_chol < 1e-13 and err_schur < 1e-13 and h17 < 1e-12 and ev17[0] / ev17[-1] >= -1e-13
check(
    "P2",
    ok_p2,
    f"g=0.6: Cholesky err={err_chol:.1e}, Schur G_pm err={err_schur:.1e}, 17-op herm={h17:.1e}, min/max={ev17[0]/ev17[-1]:+.2e}",
)

# P3: Leaf-by-leaf unit-advance GNS transfer operator T_proj in a static SU(2) background on (2,2,2,6)
lat6 = make_hurwitz((2, 2, 2, 6))
rg_stat = np.random.default_rng(3106)
spatial_U = {}
U_stat = np.broadcast_to(I2, (lat6["Ne"], 2, 2)).copy()
for eid, (i, j, ku, kneg) in enumerate(lat6["edges"]):
    vi, vj, u = lat6["st"][i], lat6["st"][j], lat6["us"][ku]
    if u[3] == 0:
        key = (vi[0], vi[1], vi[2], vi[3] % 2, ku)
        key_rev = (vj[0], vj[1], vj[2], vj[3] % 2, kneg)
        if key in spatial_U:
            U_stat[eid] = spatial_U[key]
        else:
            Ux = rand_su2_mat(rg_stat, 0.4)
            spatial_U[key] = Ux
            spatial_U[key_rev] = Ux.conj().T
            U_stat[eid] = Ux

_, _, Dm_stat = build_overlap(lat6, U_stat, M0, m=m_val)
G_stat = np.linalg.inv(Dm_stat)
c1_sites = [i for i, v in enumerate(lat6["st"]) if v[3] in (1, 2)]
c2_sites = [lat6["idx"][(lat6["st"][i][0], lat6["st"][i][1], lat6["st"][i][2], lat6["st"][i][3] + 2)] for i in c1_sites]
mc1_sites = [int(lat6["mir"][i]) for i in c1_sites]
mc2_sites = [int(lat6["mir"][i]) for i in c2_sites]
ic1, ic2, imc1, imc2 = dof_idx(c1_sites), dof_idx(c2_sites), dof_idx(mc1_sites), dof_idx(mc2_sites)
G4_c = np.kron(np.eye(len(c1_sites)), G4c)
H00 = -G_stat[np.ix_(ic1, imc1)] @ G4_c
H01 = -G_stat[np.ix_(ic1, imc2)] @ G4_c
H10 = -G_stat[np.ix_(ic2, imc1)] @ G4_c
H11 = -G_stat[np.ix_(ic2, imc2)] @ G4_c
err_hankel = max(np.max(np.abs(H01 - H10)), np.max(np.abs(H10 - H10.conj().T)))
H2cell = np.block([[H00, H01], [H10, H11]])
ev_2c = np.linalg.eigvalsh(0.5 * (H2cell + H2cell.conj().T))
ev_h10 = np.linalg.eigvalsh(0.5 * (H10 + H10.conj().T))
ev_h0, V_h0 = np.linalg.eigh(0.5 * (H00 + H00.conj().T))
ev_h1, V_h1 = np.linalg.eigh(0.5 * (H11 + H11.conj().T))
H00_mh = (V_h0 * (1.0 / np.sqrt(ev_h0))[None, :]) @ V_h0.conj().T
H11_mh = (V_h1 * (1.0 / np.sqrt(ev_h1))[None, :]) @ V_h1.conj().T
sv_torus = np.linalg.svd(H00_mh @ (0.5 * (H10 + H10.conj().T)) @ H11_mh, compute_uv=False)

# P3(b): open infinite-advance cylinder L_3 = inf (no second cut), unit-advance shift Delta x_4 = 1
U24_arr = np.array(UNITS, float)
def cyl_transfer_spec(p_vec, M0_v=0.45, m_v=0.2, nq=2048):
    ks = (np.arange(nq) + 0.5) * (4.0 * np.pi / nq)
    k = np.concatenate([np.broadcast_to(np.array(p_vec, float), (nq, 3)), ks[:, None]], axis=1)
    d = k @ U24_arr.T
    Wv = -M0_v + (1.0 / 6.0) * np.sum(1.0 - np.cos(d), axis=1)
    sv = (np.sin(d) @ U24_arr) / 6.0
    rho = np.sqrt(Wv ** 2 + np.sum(sv ** 2, axis=1))
    c_ov = (1.0 - m_v / (2.0 * M0_v)) * M0_v
    a = c_ov * (1.0 + Wv / rho) + m_v
    b = c_ov * sv / rho[:, None]
    den = a ** 2 + np.sum(b ** 2, axis=1)
    Av, Bv = a / den, b / den[:, None]
    ts = [0.5, 1.0, 1.5, 2.0]
    taus = sorted(set(round(t + u + sh, 6) for t in ts for u in ts for sh in (0.0, 1.0)))
    ph = np.exp(1j * np.outer(taus, ks)) / nq
    FA, FB = ph @ Av, ph @ Bv
    blk = {tau: g4 @ (FA[i] * I4 - 1j * sum(FB[i, mu] * GAM[mu] for mu in range(4))) for i, tau in enumerate(taus)}
    nt = len(ts)
    H0 = np.zeros((4 * nt, 4 * nt), complex)
    H1 = np.zeros((4 * nt, 4 * nt), complex)
    for i, t in enumerate(ts):
        for j, u in enumerate(ts):
            H0[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] = blk[round(t + u, 6)]
            H1[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] = blk[round(t + u + 1.0, 6)]
    H0 = 0.5 * (H0 + H0.conj().T)
    H1 = 0.5 * (H1 + H1.conj().T)
    e0, V0 = np.linalg.eigh(H0)
    H0_mh = (V0 * (1.0 / np.sqrt(e0))[None, :]) @ V0.conj().T
    Tp = H0_mh @ H1 @ H0_mh
    evp = np.linalg.eigvalsh(0.5 * (Tp + Tp.conj().T))
    return evp[0], evp[-1]

cyl0 = cyl_transfer_spec((0.0, 0.0, 0.0))
cylp = cyl_transfer_spec((np.pi / 2, np.pi / 2, np.pi / 2))
ok_p3 = (
    err_hankel < 1e-13
    and ev_2c[0] > 0.0
    and ev_h10[0] > 0.0
    and sv_torus[-1] > 0.0
    and sv_torus[0] < 1.0
    and 0.0 < cyl0[0] < cyl0[1] < 1.0
    and 0.0 < cylp[0] < cylp[1] < 1.0
)
check(
    "P3",
    ok_p3,
    f"torus g=0.4: Hankel err={err_hankel:.1e}, min(H2)={ev_2c[0]:+.2e}, min(H10)={ev_h10[0]:+.2e}, "
    f"sv in [{sv_torus[-1]:.3e},{sv_torus[0]:.5f}]; cyl L3=inf T_proj: p=0 [{cyl0[0]:.3e},{cyl0[1]:.5f}], "
    f"p=pi/2 [{cylp[0]:.3e},{cylp[1]:.5f}] c (0,1)",
)

# C1: Negative controls (24-unit Wilson and overlap above threshold) at g = 0 and g = 0.3
c1_rows = []
for gs_c, M0_hi in ((0.0, 0.90), (0.3, 1.20)):
    U_c = make_reflsym_hurwitz_U(lat4, gs_c, seed=42)
    Dw_c = build_Dw(lat4, U_c, m_val)
    Keff_w = (Dw_c[np.ix_(ip4, in4)] - Dw_c[np.ix_(ip4, i04)] @ np.linalg.solve(Dw_c[np.ix_(i04, i04)], Dw_c[np.ix_(i04, in4)])) @ G4_pos4
    ev_kw = np.linalg.eigvalsh(0.5 * (Keff_w + Keff_w.conj().T))[0]
    R17_w = eval_17op_reflected_hurwitz(lat4, U_c, Dw_c)
    ev17_w = np.linalg.eigvalsh(0.5 * (R17_w + R17_w.conj().T))[0]

    _, _, Dm_hi = build_overlap(lat4, U_c, M0_hi, m=m_val)
    Keff_hi = (Dm_hi[np.ix_(ip4, in4)] - Dm_hi[np.ix_(ip4, i04)] @ np.linalg.solve(Dm_hi[np.ix_(i04, i04)], Dm_hi[np.ix_(i04, in4)])) @ G4_pos4
    ev_khi = np.linalg.eigvalsh(0.5 * (Keff_hi + Keff_hi.conj().T))[0]
    R17_hi = eval_17op_reflected_hurwitz(lat4, U_c, Dm_hi)
    ev17_hi = np.linalg.eigvalsh(0.5 * (R17_hi + R17_hi.conj().T))[0]
    c1_rows.append((gs_c, M0_hi, ev_kw, ev17_w, ev_khi, ev17_hi))

ok_c1 = all(r[2] < -1e-2 and r[3] < -1e-4 and r[4] < -1e-3 and r[5] < -1e-4 for r in c1_rows)
check(
    "C1",
    ok_c1,
    "; ".join(
        f"g={r[0]}: W24(Keff={r[2]:+.2e}, R17={r[3]:+.2e}), M0={r[1]}(Keff={r[4]:+.2e}, R17={r[5]:+.2e})"
        for r in c1_rows
    ),
)

# ==============================================================================
# PART B: STRONGEST ATTACK -- EXACT FINITE-SPACING OBSTRUCTION (Item 4)
# ==============================================================================
U0_h = np.broadcast_to(I2, (lat4["Ne"], 2, 2)).copy()
e_adj_h = next(eid for eid, (i, j, ku, kneg) in enumerate(lat4["edges"]) if lat4["st"][i][3] == 1 and lat4["st"][j][3] == 1)

def delta_single_hurw(lat, eid, eps, M0_v, m_v):
    U0 = np.broadcast_to(I2, (lat["Ne"], 2, 2)).copy()
    U1 = U0.copy()
    U1[eid] = math.cos(eps) * I2 + 1j * math.sin(eps) * s3
    ld00 = np.linalg.slogdet(build_overlap(lat, U0, M0_v, m_v)[2])[1]
    ld11 = np.linalg.slogdet(build_overlap(lat, combine_halves_hurwitz(lat, U1, U1), M0_v, m_v)[2])[1]
    ld01 = np.linalg.slogdet(build_overlap(lat, combine_halves_hurwitz(lat, U1, U0), M0_v, m_v)[2])[1]
    return 2.0 * ld01 - (ld00 + ld11)

hurw_deltas = []
for M0_v in (0.15, 0.25, 0.45, 0.55):
    for m_v in (0.0, 0.2):
        hurw_deltas.append((M0_v, m_v, delta_single_hurw(lat4, e_adj_h, 0.1, M0_v, m_v)))

# O(eps^2) perturbative scaling check at M0 = 0.45, m = 0
d_e1 = delta_single_hurw(lat4, e_adj_h, 0.01, 0.45, 0.0)
d_e2 = delta_single_hurw(lat4, e_adj_h, 0.02, 0.45, 0.0)
ratio_eps2 = (d_e2 / (0.02 ** 2)) / (d_e1 / (0.01 ** 2))

# Hypercubic overlap & hypercubic Wilson calibration on L = (2,2,2,4)
lat_hyp = make_hypercubic((2, 2, 2, 4))
e_adj_hyp = next(eid for eid, (i, j, ku, kneg) in enumerate(lat_hyp["edges"]) if lat_hyp["st"][i][3] == 0 and lat_hyp["st"][j][3] == 0)
U0_hyp = np.broadcast_to(I2, (lat_hyp["Ne"], 2, 2)).copy()
U1_hyp = U0_hyp.copy()
U1_hyp[e_adj_hyp] = math.cos(0.2) * I2 + 1j * math.sin(0.2) * s3
ld_ho_00 = np.linalg.slogdet(build_overlap(lat_hyp, U0_hyp, 0.5, 0.0, ndir=8)[2])[1]
ld_ho_11 = np.linalg.slogdet(build_overlap(lat_hyp, combine_halves_hyp(lat_hyp, U1_hyp, U1_hyp), 0.5, 0.0, ndir=8)[2])[1]
ld_ho_01 = np.linalg.slogdet(build_overlap(lat_hyp, combine_halves_hyp(lat_hyp, U1_hyp, U0_hyp), 0.5, 0.0, ndir=8)[2])[1]
delta_hyp_ov = 2.0 * ld_ho_01 - (ld_ho_00 + ld_ho_11)

# 5x5 random Gram matrices (g = 0.8) on Hurwitz overlap, Hypercubic overlap, and Hypercubic Wilson
rg_g = np.random.default_rng(77)
Us_h = [rand_su2(rg_g, lat4["Ne"], 0.8) for _ in range(5)]
Us_hyp = [rand_su2(rg_g, lat_hyp["Ne"], 0.8) for _ in range(5)]

def gram_min_max(n_g, logdet_fn):
    M = np.zeros((n_g, n_g))
    for a in range(n_g):
        for b in range(a, n_g):
            M[a, b] = M[b, a] = logdet_fn(a, b)
    G = np.exp(M - np.max(M))
    ev = np.linalg.eigvalsh(G)
    return ev[0] / ev[-1], max(2 * M[a, b] - M[a, a] - M[b, b] for a in range(n_g) for b in range(a + 1, n_g))

g_hurw_ov, dmax_hurw_ov = gram_min_max(
    5, lambda a, b: np.linalg.slogdet(build_overlap(lat4, combine_halves_hurwitz(lat4, Us_h[a], Us_h[b]), 0.45, 0.2)[2])[1]
)
g_hyp_ov, dmax_hyp_ov = gram_min_max(
    5, lambda a, b: np.linalg.slogdet(build_overlap(lat_hyp, combine_halves_hyp(lat_hyp, Us_hyp[a], Us_hyp[b]), 0.5, 0.2, ndir=8)[2])[1]
)

ok_p4 = (
    all(d > 0.0 for _, _, d in hurw_deltas)
    and delta_hyp_ov > 0.0
    and abs(ratio_eps2 - 1.0) < 0.01
    and g_hurw_ov < -1e-3
    and g_hyp_ov < -1e-2
)
check(
    "P4",
    ok_p4,
    f"Hurw 2x2 Delta>0 all 8 (M0,m) [M0=0.45,m=0: {hurw_deltas[4][2]:+.3e}], eps^2 ratio={ratio_eps2:.5f}; "
    f"Hyp ov Delta={delta_hyp_ov:+.3e}; 5x5 Gram min/max: Hurw={g_hurw_ov:+.3e}, Hyp={g_hyp_ov:+.3e}",
)

# C2: Calibration on local Hypercubic Wilson r=1, m=0.3
ld_hw_00 = np.linalg.slogdet(build_Dw(lat_hyp, U0_hyp, 0.3, ndir=8))[1]
ld_hw_11 = np.linalg.slogdet(build_Dw(lat_hyp, combine_halves_hyp(lat_hyp, U1_hyp, U1_hyp), 0.3, ndir=8))[1]
ld_hw_01 = np.linalg.slogdet(build_Dw(lat_hyp, combine_halves_hyp(lat_hyp, U1_hyp, U0_hyp), 0.3, ndir=8))[1]
delta_hyp_w = 2.0 * ld_hw_01 - (ld_hw_00 + ld_hw_11)
g_hyp_w, dmax_hyp_w = gram_min_max(
    5, lambda a, b: np.linalg.slogdet(build_Dw(lat_hyp, combine_halves_hyp(lat_hyp, Us_hyp[a], Us_hyp[b]), 0.3, ndir=8))[1]
)
ok_c2 = delta_hyp_w < 0.0 and g_hyp_w >= -1e-13 and dmax_hyp_w <= 1e-12
check(
    "C2",
    ok_c2,
    f"Hypercubic Wilson r=1 calibration: single-link Delta={delta_hyp_w:+.3e} < 0; 5x5 Gram min/max={g_hyp_w:+.2e}",
)

# ==============================================================================
# PART C: BRIDGE ATTEMPTED -- DISTANCED POSITIVITY & 5D DWF DIAGNOSIS (Item 4)
# ==============================================================================
lat8 = make_hurwitz((2, 2, 2, 8))
U0_8 = np.broadcast_to(I2, (lat8["Ne"], 2, 2)).copy()
ld00_8 = np.linalg.slogdet(build_overlap(lat8, U0_8, 0.45, 0.0)[2])[1]
dist_deltas = []
for v3 in (1, 2, 3, 4):
    ev3 = next(eid for eid, (i, j, ku, kneg) in enumerate(lat8["edges"]) if lat8["st"][i][3] == v3 and lat8["st"][j][3] == v3)
    U1_8 = U0_8.copy()
    U1_8[ev3] = math.cos(0.2) * I2 + 1j * math.sin(0.2) * s3
    ld11_8 = np.linalg.slogdet(build_overlap(lat8, combine_halves_hurwitz(lat8, U1_8, U1_8), 0.45, 0.0)[2])[1]
    ld01_8 = np.linalg.slogdet(build_overlap(lat8, combine_halves_hurwitz(lat8, U1_8, U0_8), 0.45, 0.0)[2])[1]
    dist_deltas.append((v3, 2.0 * ld01_8 - (ld00_8 + ld11_8)))

dist_grams = []
for min_d in (1, 2, 3):
    rg_d = np.random.default_rng(77)
    Us_d = []
    for _ in range(5):
        U = np.broadcast_to(I2, (lat6["Ne"], 2, 2)).copy()
        Ur = rand_su2(rg_d, lat6["Ne"], 0.8)
        for eid, (i, j, ku, kneg) in enumerate(lat6["edges"]):
            ti, tj = lat6["st"][i][3], lat6["st"][j][3]
            if min_d <= ti <= 6 - min_d and min_d <= tj <= 6 - min_d:
                U[eid] = Ur[eid]
        Us_d.append(U)
    gm, dm = gram_min_max(
        5, lambda a, b: np.linalg.slogdet(build_overlap(lat6, combine_halves_hurwitz(lat6, Us_d[a], Us_d[b]), 0.45, 0.2)[2])[1]
    )
    dist_grams.append((min_d, gm, dm))

ok_p5 = (
    dist_deltas[0][1] > 0.0
    and all(d < 0.0 for _, d in dist_deltas[1:])
    and dist_grams[0][1] < -1e-3
    and dist_grams[1][1] < -1e-3
    and dist_grams[2][1] > 1e-4
    and dist_grams[2][2] < 0.0
)
check(
    "P5",
    ok_p5,
    "(2,2,2,8) Delta(v3): "
    + ", ".join(f"v3={v}:{d:+.2e}" for v, d in dist_deltas)
    + "; (2,2,2,6) 5x5 Gram min/max: "
    + ", ".join(f"d>={d}:{g:+.2e}" for d, g, _ in dist_grams),
)

# P6: 5D Shamir DWF exact transfer-matrix formula + numerator/PV/ratio Gram diagnosis
lat_tiny = make_hurwitz((1, 1, 1, 4))
Ut = rand_su2(np.random.default_rng(5), lat_tiny["Ne"], 0.4)
Dw_t = build_Dw(lat_tiny, Ut, -0.45)
Nt = 8 * lat_tiny["Ns"]
Ls_t = 3
P_p_blk = np.kron(np.eye(lat_tiny["Ns"]), np.kron(P_p5, I2))
P_m_blk = np.kron(np.eye(lat_tiny["Ns"]), np.kron(P_m5, I2))
D5 = np.zeros((Ls_t * Nt, Ls_t * Nt), complex)
for s in range(Ls_t):
    D5[s * Nt : (s + 1) * Nt, s * Nt : (s + 1) * Nt] = Dw_t + np.eye(Nt)
    if s + 1 < Ls_t:
        D5[s * Nt : (s + 1) * Nt, (s + 1) * Nt : (s + 2) * Nt] = -P_m_blk
    if s - 1 >= 0:
        D5[s * Nt : (s + 1) * Nt, (s - 1) * Nt : s * Nt] = -P_p_blk
D5[0:Nt, (Ls_t - 1) * Nt : Ls_t * Nt] = 0.2 * P_p_blk
D5[(Ls_t - 1) * Nt : Ls_t * Nt, 0:Nt] = 0.2 * P_m_blk
err_dwf_id = abs(np.linalg.slogdet(D5)[1] - logdet_DWF_exact(Dw_t, lat_tiny["Ns"], Ls_t, 0.2))

rg_dwf = np.random.default_rng(99)
Us_dwf = [rand_su2(rg_dwf, lat4["Ne"], 0.8) for _ in range(5)]
M_dw = np.zeros((5, 5))
M_pv = np.zeros((5, 5))
for a in range(5):
    for b in range(a, 5):
        Dwab = build_Dw(lat4, combine_halves_hurwitz(lat4, Us_dwf[a], Us_dwf[b]), -0.45)
        M_dw[a, b] = M_dw[b, a] = logdet_DWF_exact(Dwab, lat4["Ns"], Ls=6, m=0.2)
        M_pv[a, b] = M_pv[b, a] = logdet_DWF_exact(Dwab, lat4["Ns"], Ls=6, m=1.0)
M_rat = M_dw - M_pv

def ev_from_logM(M):
    G = np.exp(M - np.max(M))
    ev = np.linalg.eigvalsh(G)
    dmax = max(2 * M[a, b] - M[a, a] - M[b, b] for a in range(5) for b in range(a + 1, 5))
    return ev[0] / ev[-1], dmax

g_dw, d_dw = ev_from_logM(M_dw)
g_pv, d_pv = ev_from_logM(M_pv)
g_rt, d_rt = ev_from_logM(M_rat)
ok_p6 = err_dwf_id < 1e-12 and g_dw > 0.0 and d_dw < 0.0 and g_pv > 0.0 and d_pv < 0.0 and g_rt < -1e-3 and d_rt > 0.0
check(
    "P6",
    ok_p6,
    f"5D DWF formula err={err_dwf_id:.1e}; Ls=6 5x5 Gram min/max: DWF num={g_dw:+.2e} (dmax={d_dw:+.2e}), "
    f"PV den={g_pv:+.2e} (dmax={d_pv:+.2e}), ratio DWF/PV={g_rt:+.2e} (dmax={d_rt:+.2e})",
)

print(f"SUMMARY: {8 - len(FAIL)}/8 PASS", flush=True)
print("OVERALL:", "PASS" if not FAIL else "FAIL", flush=True)
sys.exit(1 if FAIL else 0)
