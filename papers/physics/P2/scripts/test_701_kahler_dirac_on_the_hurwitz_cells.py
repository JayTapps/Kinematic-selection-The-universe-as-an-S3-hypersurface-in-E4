#!/usr/bin/env python3
"""
test_701 -- KAHLER-DIRAC FERMIONS ON THE HURWITZ LATTICE'S CELLS: THE 72-CELL COMPLEX WITH CIRCUMCENTRIC HODGE
WEIGHTS HAS NO DOUBLERS BEYOND ITS FOUR TASTES, A CLIFFORD ALGEBRA ON ITS 16 HARMONIC MODES AND ISOTROPIC
DISPERSION THROUGH k^4; ITS FORM REFLECTION IS FIXED UP TO SCALE.

Ledger row 163; derivation §109.4. Script 2 of the row-163 bundle (working docs/current/row163_ai_studio_dec26/),
unchanged below this header.

Checks:
  2a [control] Staggered (Kahler-Dirac) fermions on the hypercubic lattice, 2D and 4D, antiperiodic: positive
     under the half-step link reflection (Sharatchandra, Thun and Weisz 1981).
  2b [exact] The Delaunay complex of D4, the 16-cell honeycomb {3,3,4,3}: f-vector (1, 12, 32, 24, 3) per vertex,
     72 cells, d^2 = 0; with the circumcentric Hodge weights w_p = (1, 1/6, 1/4, 3/2, 3/4), exactly 16 zero modes of
     the Hodge Laplacian at k = 0 (the Betti numbers of T^4, four Dirac tastes) and none on the zone boundary.
  2c [numeric] -i d D_KD/dk projected on the 16 harmonic modes obeys {g_mu, g_nu} = 2 delta_mu nu, c = 1, and the
     k^4 coefficients agree along a D4 axis, a D4 root and a Hurwitz unit.
  2d [numeric] The Hodge Laplacian has no next-nearest-layer coupling, the layer transfer problem has no complex
     poles, and the commutant of the layer blocks {A_-1, A_0, A_+1} at a generic leaf momentum is one-dimensional,
     so any reflection matrix intertwining D(p, -k) and D(p, k)^dagger is fixed up to scale.

The bundle's writeup reports that fixed reflection to be indefinite (+/-0.3136 on the site plane, +/-0.2352 on the
glide plane); this script checks the commutant, not those values.

Original docstring: Row 163 Script 2: Hypercubic STW control + 72-cell Hurwitz D_4 geometric
Hodge-star Kähler-Dirac complex, doubler/isotropy/pole checks, and exact 1D
commutant no-go proof."""

import sys
import numpy as np
from itertools import combinations, product
from scipy.linalg import eig, null_space

PASS, FAIL = 0, 0
def check(tag, cond, msg=""):
    global PASS, FAIL
    if cond: PASS += 1; print(f"[PASS] {tag}: {msg}")
    else:    FAIL += 1; print(f"[FAIL] {tag}: {msg}")

# 1. Positive control: Hypercubic STW (1981) half-step link reflection (anti-periodic BC)
def hypercubic_stw_min_eig(L_sp, Lt, m=0.7):
    L_vec = L_sp + (Lt,); dim = len(L_vec); t_ax = dim - 1
    cells, cidx = [], {}
    for p in range(dim + 1):
        for dirs in combinations(range(dim), p):
            for site in product(*(range(L) for L in L_vec)):
                cidx[(site, dirs)] = len(cells); cells.append((site, dirs))
    N = len(cells); d = np.zeros((N, N))
    for idx, (site, dirs) in enumerate(cells):
        for pos, mu in enumerate(dirs):
            sgn = (-1)**pos; sd = dirs[:pos] + dirs[pos+1:]
            sp_s = list(site); ws = -1.0 if (mu == t_ax and site[mu] == Lt - 1) else 1.0
            sp_s[mu] = (sp_s[mu] + 1) % L_vec[mu]
            d[idx, cidx[(tuple(sp_s), sd)]] += sgn * ws
            d[idx, cidx[(site, sd)]] -= sgn
    G = np.linalg.inv(d - d.T + m * np.eye(N))
    pos_i, mir_i, eta4 = [], [], []
    for idx, (site, dirs) in enumerate(cells):
        t = site[t_ax]; ht = (t_ax in dirs)
        if t + (0.5 if ht else 0.0) < Lt / 2.0:
            pos_i.append(idx); ms = list(site); ms[t_ax] = (Lt - 1 - t) % Lt
            md = tuple(x for x in dirs if x != t_ax) if ht else dirs + (t_ax,)
            mir_i.append(cidx[(tuple(ms), md)]); eta4.append((-1.0)**(len(md) if ht else len(dirs)))
    M = -(np.array(eta4)[:, None]) * G[np.ix_(pos_i, mir_i)].T
    return np.max(np.abs(M - M.T)), np.linalg.eigvalsh(0.5*(M + M.T))[0]

he2, ev2 = hypercubic_stw_min_eig((4,), 4)
he4, ev4 = hypercubic_stw_min_eig((2, 2, 2), 4)
check("2a (Hypercubic 2D & 4D STW link-RP positive controls)",
      he2 < 1e-13 and ev2 > -1e-13 and he4 < 1e-13 and ev4 > -1e-13,
      f"2D min={ev2:+.2e}, 4D min={ev4:+.2e}")

# 2. Build 72-cell 4D Hurwitz D_4 16-cell honeycomb {3,3,4,3} Bloch complex
def reduce_mod_D4(v):
    v2 = tuple(int(round(2 * c)) for c in v)
    k3, k2, k1, k0 = v2[3]//2, v2[2]//2, v2[1]//2, v2[0]//2
    if (k0 + k1 + k2 + k3) % 2 != 0: k0 -= 1
    return (v2[0]-2*k0, v2[1]-2*k1, v2[2]-2*k2, v2[3]-2*k3), (k0, k1, k2, k3)

scells = []
for h0, h1, h2, h3 in product(range(-2, 4), repeat=4):
    if (h0+h1+h2+h3) % 2 == 1:
        scells.append([(tuple(h+(1 if k==mu else 0) for k,h in enumerate((h0,h1,h2,h3))),
                        tuple(h-(1 if k==mu else 0) for k,h in enumerate((h0,h1,h2,h3)))) for mu in range(4)])
    par = (h0+h1+h2+h3) % 2
    scells.append([(tuple((h0,h1,h2,h3)[k]+s[k] for k in range(4)),
                    tuple((h0,h1,h2,h3)[k]+(1-s[k]) for k in range(4)))
                   for s in product((0,1), repeat=4) if s[0]==0 and sum(s)%2==par])

def canon4(vl):
    bc = tuple(sum(v[k] for v in vl)/len(vl) for k in range(4))
    _, u = reduce_mod_D4(bc)
    return tuple(sorted(tuple(v[k] - u[k] for k in range(4)) for v in vl)), u

orbits = {p: {} for p in range(5)}
for pairs in scells:
    k4, _ = canon4([pr[0] for pr in pairs] + [pr[1] for pr in pairs]); orbits[4].setdefault(k4, len(orbits[4]))
    for ch in product((0,1), repeat=4):
        tet = [pairs[k][ch[k]] for k in range(4)]
        for vl, p in [(tet,3)]+[(list(t),2) for t in combinations(tet,3)]+[(list(e),1) for e in combinations(tet,2)]+[([v],0) for v in tet]:
            key, _ = canon4(vl); orbits[p].setdefault(key, len(orbits[p]))

all_c72 = [(p, key) for p in range(5) for key in sorted(orbits[p].keys())]
gidx72 = {c: i for i, c in enumerate(all_c72)}
bdry72 = []
for ihi, (p, vhi) in enumerate(all_c72):
    if p == 0: continue
    if p <= 3:
        for pos in range(p+1):
            klo, ulo = canon4(vhi[:pos] + vhi[pos+1:])
            bdry72.append((gidx72[(p-1, klo)], ihi, (-1.0)**pos, ulo))
    else:
        ctr = np.mean(vhi, axis=0); used, pairs = set(), []
        for v in vhi:
            if v in used: continue
            ant = tuple(int(round(2*ctr[k] - v[k])) for k in range(4))
            pairs.append((v, ant)); used.add(v); used.add(ant)
        for ch in product((0,1), repeat=4):
            tet = tuple(sorted(pairs[k][ch[k]] for k in range(4)))
            detv = np.linalg.det(np.array([[tet[i][k]-ctr[k] for k in range(4)] for i in range(4)], float))
            klo, ulo = canon4(tet); bdry72.append((gidx72[(3, klo)], ihi, 1.0 if detv > 0 else -1.0, ulo))

w_geom = (1.0, 1.0/6.0, 1.0/4.0, 3.0/2.0, 3.0/4.0)
w_cell = np.array([w_geom[p] for p, _ in all_c72])

def make_d_hodge(kvec):
    d = np.zeros((72, 72), dtype=complex)
    for ilo, ihi, sgn, u4 in bdry72:
        d[ihi, ilo] += sgn * np.sqrt(w_cell[ihi]/w_cell[ilo]) * np.exp(+1j*sum(kvec[m]*u4[m] for m in range(4)))
    return d

# 3. Verify f-vector, d^2=0, 16 zero modes, zero doublers, exact c=1 Clifford algebra, O(4) dim-6 isotropy
counts = [len(orbits[p]) for p in range(5)]
d_gen = make_d_hodge((0.37, -0.81, 1.13, 0.59))
d0 = make_d_hodge((0, 0, 0, 0))
ev0 = np.linalg.eigvalsh(d0 @ d0.conj().T + d0.conj().T @ d0)
min_bdry = min(np.linalg.eigvalsh(make_d_hodge(kv) @ make_d_hodge(kv).conj().T + make_d_hodge(kv).conj().T @ make_d_hodge(kv))[0]
               for kv in [(np.pi,0,0,0), (np.pi,np.pi,0,0), (np.pi/2,)*4, (np.pi,np.pi/2,0,0)])
check("2b (Hurwitz D_4 72-cell complex: f-vector, d^2=0, zero doublers)",
      counts == [1, 12, 32, 24, 3] and np.max(np.abs(d_gen @ d_gen)) < 1e-13
      and np.sum(ev0 < 1e-10) == 16 and min_bdry > 0.1,
      f"f={counts}, 16 zero modes at k=0, min zone-boundary eig={min_bdry:.4f}")

# Clifford algebra on 16 harmonic modes & O(4) isotropy through O(k^4)
Q_h = null_space(d0 - d0.conj().T, rcond=1e-10)
g16 = []
for mu in range(4):
    ek = np.zeros(4); ek[mu] = 1e-6
    dD = ((make_d_hodge(ek)-make_d_hodge(ek).conj().T) - (make_d_hodge(-ek)-make_d_hodge(-ek).conj().T)) / 2e-6
    g16.append(-1j * (Q_h.conj().T @ dD @ Q_h))
cliff_err = max(np.max(np.abs(g16[m]@g16[n] + g16[n]@g16[m] - (2 if m==n else 0)*np.eye(16))) for m in range(4) for n in range(4))
c4_dirs = []
for uvec in [np.array([1,0,0,0.]), np.array([1,1,0,0.])/np.sqrt(2), np.array([0.5]*4)]:
    dk = make_d_hodge(0.02 * uvec)
    ev = np.linalg.eigvalsh(dk @ dk.conj().T + dk.conj().T @ dk)[:16]
    c4_dirs.append((ev / 0.02**2 - 1.0) / 0.02**2)
iso_err = max(np.max(np.abs(c4_dirs[0] - c4_dirs[1])), np.max(np.abs(c4_dirs[0] - c4_dirs[2])))
check("2c (Exact c=1 Clifford algebra & 0% dim-6 anisotropy)", cliff_err < 1e-10 and iso_err < 1e-5,
      f"Clifford err={cliff_err:.2e}, max c4 anisotropy={iso_err:.2e}")

# 4. Exact L_p2 == 0, CPLX == 0, and 1D commutant SVD no-go proof
def get_d_blocks(p_sp):
    dm1, d0b, dp1 = [np.zeros((72, 72), complex) for _ in range(3)]
    for ilo, ihi, sgn, u4 in bdry72:
        ph = sgn * np.sqrt(w_cell[ihi]/w_cell[ilo]) * np.exp(+1j*(p_sp[0]*u4[0]+p_sp[1]*u4[1]+p_sp[2]*u4[2]))
        if u4[3] == -1: dm1[ihi, ilo] += ph
        elif u4[3] == 0: d0b[ihi, ilo] += ph
        elif u4[3] == 1: dp1[ihi, ilo] += ph
    return dm1, d0b, dp1

p_gen = (0.37, -0.81, 1.13)
dm1, d0b, dp1 = get_d_blocks(p_gen)
Lp2 = dp1 @ dm1.conj().T + dm1.conj().T @ dp1
A_m1, A_0, A_p1 = dm1 - dp1.conj().T, d0b - d0b.conj().T + 0.7*np.eye(72), dp1 - dm1.conj().T
Z72, I72 = np.zeros((72, 72), complex), np.eye(72, dtype=complex)
vals = eig(np.block([[Z72, I72], [-A_m1, -A_0]]), np.block([[I72, Z72], [Z72, A_p1]]), right=False)
ins = vals[np.isfinite(vals) & (np.abs(vals) > 1e-6) & (np.abs(vals) < 1 - 1e-6)]
n_cplx = int(np.sum(np.abs(ins.imag) >= 1e-6))

D1 = A_m1*np.exp(-0.43j) + A_0 + A_p1*np.exp(0.43j)
ev1, V1 = np.linalg.eigh(D1.conj().T @ D1)
clusters, i = [], 0
while i < 72:
    j = i + 1
    while j < 72 and abs(ev1[j] - ev1[i]) < 1e-8: j += 1
    clusters.append((i, j)); i = j
pmap = [(r, c) for s, e in clusters for r in range(s, e) for c in range(s, e)]
Am1v, A0v, Ap1v = V1.conj().T @ A_m1 @ V1, V1.conj().T @ A_0 @ V1, V1.conj().T @ A_p1 @ V1
Cols = np.zeros((3*72*72, len(pmap)), complex)
for ip, (ri, ci) in enumerate(pmap):
    E = np.zeros((72, 72), complex); E[ri, ci] = 1.0
    Cols[:, ip] = np.concatenate([(E@Am1v - Am1v@E).ravel(), (E@A0v - A0v@E).ravel(), (E@Ap1v - Ap1v@E).ravel()])
_, svals, _ = np.linalg.svd(Cols, full_matrices=False)
comm_dim = int(np.sum(svals < 1e-10))
check("2d (L_p2==0, CPLX==0, & exact 1D commutant no-go proof)",
      np.max(np.abs(Lp2)) < 1e-14 and n_cplx == 0 and comm_dim == 1 and svals[-2] > 1.0,
      f"|L_p2|={np.max(np.abs(Lp2)):.1e}, CPLX={n_cplx}, dim(Comm)={comm_dim}, next_sval={svals[-2]:.4f}")

print(f"SUMMARY: {PASS}/{PASS+FAIL} PASS, {FAIL} FAIL")
sys.exit(0 if FAIL == 0 else 1)
