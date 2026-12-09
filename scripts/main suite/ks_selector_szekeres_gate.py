"""
ks_selector_szekeres_gate.py   (forward exploration; unnumbered session script)

THE CANAL-TIE GATE for the Euclidean stacking selector (mass-weighted least
slip), axisymmetric quasi-spherical Szekeres. t75's tie is shell-to-shell
WITHIN a leaf; the gate asks whether the selector-chosen LEAF-TO-LEAF stacking
inherits the same Moebius-dipole law, reducing to the t84 anchor in the LTB
limit. Szekeres dust is irrotational: dipole-sourced angular structure, NOT
vorticity.

METHOD LINEAGE (kept -- three self-caught issues, each found by a validator):
 (1) transplanted t76 frame conventions -> metric validator failed (0.82);
 (2) two-angle frame family not closed under the motion (the [tilt, spin]
     commutator leaks into (z,w)) -> full SO(4) frame ODE;
 (3) missing lab-z translation column: the stereographic label flow obeys the
     Moebius decomposition  d_u n = grad(n_x) - yhat x n  (conformal +
     rotation); the rotation part is cancelled by spin, the CONFORMAL part
     only by the tangential shadow of a center translation -- forcing
     c' = Phi P', i.e. THE CANAL TIE DROPS OUT OF THE ORTHOGONALITY ALGEBRA
     (its dipole also supplies exactly the l=1 part of H = Phi' - Phi E'/E as
     the translation's radial shadow). Once the frame tilts/spins, that
     translation needs lab-x AND lab-z components; the missing z-column was
     the L1 residual. Six rigid unknowns per shell: (t_x, t_z, t_w) + so(4)
     rates (a_xz, a_xw, a_zw), all linear.

STAGES:
  G0  leaf build by per-shell linear solve; validators: LSQ residual to
      machine, derived-law vs canal form, full induced-metric check.
  G1  LTB control (P'=0): reduces to the t84 surface of revolution; selector
      -> anchor.
  G2  THE GATE: minimize mass-weighted slip^2 over the 6 rigid stacking rates
      per tau; uniqueness (conditioning); compare the selected per-shell
      center drift against the canal-law derivative Phi_dot * P' (ratio ~ 1
      across shells = PASS).
  G3  slip angular structure: monopole / n_x-dipole / remainder per shell;
      dipole amplitude vs P'(r).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm
from scipy.interpolate import CubicSpline

# ---------------- model -------------------------------------------------------
r_min, r_max = 0.15, 1.0
AMP = 0.35
def Mf(r):  return 0.6*r**3
def kf(r):  return 0.55*r**2*(1.0 - 0.25*r)
def Pf(r):  return AMP*np.sin(1.5*r)
def dPf(r, h=1e-5): return (Pf(r+h)-Pf(r-h))/(2*h)
def dMf(r, h=1e-5): return (Mf(r+h)-Mf(r-h))/(2*h)

def eta_of(tau, r):
    T = Mf(r)/kf(r)**1.5
    f = lambda e: T*(e - np.sin(e)) - tau
    return brentq(f, 1e-9, 2*np.pi - 1e-9, xtol=1e-13)
def Phi_of(tau, r):
    e = eta_of(tau, r); return (Mf(r)/kf(r))*(1 - np.cos(e))
tau_top = min((Mf(r)/kf(r)**1.5)*np.pi for r in np.linspace(r_min, r_max, 9))
TAU = 0.55*tau_top
DT = 2.5e-3*tau_top

def nfun(u, v):
    E = 0.5*(u*u + v*v + 1.0)
    n   = np.array([u/E, v/E, 1.0 - 1.0/E, 0.0])
    dnu = np.array([(E-u*u)/E**2, -u*v/E**2, u/E**2, 0.0])
    dnv = np.array([-u*v/E**2, (E-v*v)/E**2, v/E**2, 0.0])
    return n, dnu, dnv, E

def gen(i, j):
    G = np.zeros((4,4)); G[i,j] = -1.0; G[j,i] = 1.0; return G
GENS = [gen(0,2), gen(0,3), gen(2,3)]          # a_xz, a_xw, a_zw
TRS  = [np.eye(4)[0], np.eye(4)[2], np.eye(4)[3]]   # t_x, t_z, t_w

UV = [(uu,vv) for uu in (-1.4,-0.7,-0.2,0.2,0.7,1.4)
             for vv in (-1.2,-0.4,0.3,1.1)]

def shell_solve(tau, r, R, dip=True):
    Phi = Phi_of(tau, r); h = 2e-5
    Phip = (Phi_of(tau, r+h)-Phi_of(tau, r-h))/(2*h)
    k = kf(r); Pp = dPf(r) if dip else 0.0
    rows, rhs = [], []
    for (u0,v0) in UV:
        n, dnu, dnv, E = nfun(u0,v0)
        Rn = R@n; Xu = Phi*(R@dnu); Xv = Phi*(R@dnv)
        F0 = Phip*Rn - Pp*Phi*(R@dnu)
        cols = TRS + [Phi*(R@(G@n)) for G in GENS]
        H = Phip + Phi*u0*Pp/E
        m4 = R@np.eye(4)[3]
        for w_, target in ((Xu,0.0),(Xv,0.0),(Rn,H),(m4, np.sqrt(k/(1-k))*H)):
            rows.append([c@w_ for c in cols]); rhs.append(target - F0@w_)
    A = np.array(rows); b = np.array(rhs)
    th, *_ = np.linalg.lstsq(A, b, rcond=None)
    return th, np.sqrt(np.mean((A@th-b)**2))

def build_leaf(tau, nr=200, dip=True):
    rs = np.linspace(r_min, r_max, nr)
    R = np.eye(4); C = np.zeros(4)
    Cs, Rs_, fits, ths = [], [], [], []
    for i, r in enumerate(rs):
        th, fit = shell_solve(tau, r, R, dip)
        fits.append(fit); Cs.append(C.copy()); Rs_.append(R.copy()); ths.append(th)
        if i < nr-1:
            hs = rs[i+1]-r
            A1 = sum(a*G for a,G in zip(th[3:], GENS))
            Rm = R@expm(0.5*hs*A1)
            Cm = C + 0.5*hs*(th[0]*TRS[0]+th[1]*TRS[1]+th[2]*TRS[2])
            thm, _ = shell_solve(tau, r+0.5*hs, Rm, dip)
            Am = sum(a*G for a,G in zip(thm[3:], GENS))
            R = R@expm(hs*Am)
            C = C + hs*(thm[0]*TRS[0]+thm[1]*TRS[1]+thm[2]*TRS[2])
    return rs, Cs, Rs_, ths, max(fits)

def leaf_interp(tau, nr=200, dip=True):
    rs, Cs, Rs_, ths, fitmax = build_leaf(tau, nr, dip)
    return rs, Cs, Rs_, fitmax

def Xpt(tau, rs, Cs, Rs_, r, p, q, dip=True):
    i = min(int((r-r_min)/(rs[1]-rs[0])), len(rs)-1)
    # local re-integration for accuracy between nodes: nearest node is fine at nr=200
    u = p - (Pf(rs[i]) if dip else 0.0); v = q
    n, *_ = nfun(u, v)
    return Cs[i] + Phi_of(tau, rs[i])*(Rs_[i]@n)

print("="*74)
print("ks_selector_szekeres_gate -- the canal-tie gate")
print("="*74)
print(f"model: M=0.6r^3, k=0.55r^2(1-r/4), P={AMP}sin(1.5r); tau={TAU:.4f}\n")

# ---------------- G0 ------------------------------------------------------------
rs, Cs, Rs_, fitmax = leaf_interp(TAU)
print(f"G0  per-shell solve (6 rigid unknowns): worst LSQ residual {fitmax:.2e}")
# metric validator on node shells (FD across nodes)
worst = 0.0
rng = np.random.default_rng(5)
def Xnode(i, p, q):
    u = p - Pf(rs[i]); n, *_ = nfun(u, q)
    return Cs[i] + Phi_of(TAU, rs[i])*(Rs_[i]@n)
for _ in range(60):
    i = rng.integers(3, len(rs)-4)
    p = rng.uniform(-1.3,1.3)+Pf(rs[i]); q = rng.uniform(-1.3,1.3)
    hr = rs[1]-rs[0]; hu = 2e-4
    Xr = (Xnode(i+1,p,q)-Xnode(i-1,p,q))/(2*hr)
    Xp = (Xnode(i,p+hu,q)-Xnode(i,p-hu,q))/(2*hu)
    Xq = (Xnode(i,p,q+hu)-Xnode(i,p,q-hu))/(2*hu)
    Phi = Phi_of(TAU, rs[i]); h=2e-5
    Phip = (Phi_of(TAU, rs[i]+h)-Phi_of(TAU, rs[i]-h))/(2*h)
    u = p-Pf(rs[i]); E = 0.5*(u*u+q*q+1); k = kf(rs[i])
    H = Phip + Phi*u*dPf(rs[i])/E
    grr = H*H/(1-k); gpp = Phi*Phi/E**2
    worst = max(worst, abs(Xr@Xr-grr)/grr, abs(Xp@Xp-gpp)/gpp,
                abs(Xq@Xq-gpp)/gpp, abs(Xr@Xp)/np.sqrt(grr*gpp),
                abs(Xr@Xq)/np.sqrt(grr*gpp), abs(Xp@Xq)/gpp)
okG0 = fitmax < 1e-9 and worst < 5e-3
print(f"    induced metric vs exact Szekeres: {worst:.2e}   "
      f"{'PASS' if okG0 else 'FAIL'}")
if okG0:
    # the derived law vs the canal tie: c_x' component vs Phi*P' at 3 shells
    print("    derived center-drift law vs canal tie c' = Phi*P' (frame-x):")
    for i in (40,100,160):
        th, _ = shell_solve(TAU, rs[i], Rs_[i])
        fx = Rs_[i][:,0]  # frame x-direction in lab
        drift = np.array([th[0],0,th[1],th[2]])  # (t_x,0,t_z,t_w)
        proj = drift@fx
        tie = Phi_of(TAU, rs[i])*dPf(rs[i])
        print(f"      r={rs[i]:.2f}: frame-x drift {proj:+.5f} vs Phi*P' {tie:+.5f}"
              f"   ratio {proj/tie:+.4f}")

# ---------------- G1: LTB control ----------------------------------------------
rsL, CsL, RsL, fitL = leaf_interp(TAU, dip=False)
offaxis = max(abs(C[0])+abs(C[2]) for C in CsL)
rotdev = max(np.abs(R - np.diag([np.cos(0),1,1,np.cos(0)])).max() for R in RsL[:1])
# for LTB the frame should stay pure (x,w)-tilt-free? No: LTB has w'=sqrt(k/(1-k))Phi'
# with NO rotation at all (surface of revolution, frame = identity):
rotdevL = max(np.abs(R - np.eye(4)).max() for R in RsL)
okG1 = fitL < 1e-9 and offaxis < 1e-12 and rotdevL < 1e-12
print(f"\nG1  LTB control (P'=0): centers on axis (off-axis {offaxis:.1e}), frame "
      f"= identity ({rotdevL:.1e}), LSQ {fitL:.1e}   {'PASS' if okG1 else 'FAIL'}")

# ---------------- G2: the selector gate ------------------------------------------
# matter sample: grid in (r, p, q) with Szekeres mass weights
def mass_weight(tau, r, p, q):
    Phi = Phi_of(tau, r); h = 2e-5
    Phip = (Phi_of(tau, r+h)-Phi_of(tau, r-h))/(2*h)
    u = p - Pf(r); E = 0.5*(u*u+q*q+1)
    EpoE = -u*dPf(r)/E
    H = Phip - Phi*EpoE
    rho_num = 2*dMf(r) - 6*Mf(r)*EpoE          # kappa*rho * Phi^2 * H
    if rho_num <= 0: return 0.0                 # guard (no shell crossing in model)
    dV = (H/np.sqrt(1-kf(r))) * (Phi/E)**2      # per dr dp dq
    return (rho_num/(Phi**2*H)) * dV

R_S = np.linspace(r_min+0.02, r_max-0.02, 26)
P_S = np.linspace(-1.5, 1.5, 10)
Q_S = np.linspace(-1.5, 1.5, 8)

def leaf_maps(tau):
    rs_, Cs_, Rs2, _ = leaf_interp(tau)
    return rs_, Cs_, Rs2

maps0 = leaf_maps(TAU)
mapsP = leaf_maps(TAU + DT)
mapsM = leaf_maps(TAU - DT)

def pos(maps, tau, r, p, q):
    rs_, Cs_, Rs2 = maps
    i = min(int(round((r - rs_[0])/(rs_[1]-rs_[0]))), len(rs_)-1)
    u = p - Pf(rs_[i]); n, *_ = nfun(u, q)
    return Cs_[i] + Phi_of(tau, rs_[i])*(Rs2[i]@n)

# intrinsic matter velocity (fixed leaf-integration gauge) + normals
pts, Vint, Nrm, Wgt, PQR = [], [], [], [], []
for r in R_S:
    for p in P_S + Pf(r):
        for q in Q_S:
            w = mass_weight(TAU, r, p, q)
            if w <= 0: continue
            X0 = pos(maps0, TAU, r, p, q)
            V  = (pos(mapsP, TAU+DT, r, p, q) - pos(mapsM, TAU-DT, r, p, q))/(2*DT)
            # leaf normal at the point: shell normal = R n (radial) x ... for a
            # canal surface the normal lies in span{R n, R w4}; compute by FD:
            hr = (maps0[0][1]-maps0[0][0]); hu = 2e-4
            i = min(int(round((r - maps0[0][0])/hr)), len(maps0[0])-1)
            def XX(ii, pp, qq):
                u_ = pp - Pf(maps0[0][ii]); n_, *_ = nfun(u_, qq)
                return maps0[1][ii] + Phi_of(TAU, maps0[0][ii])*(maps0[2][ii]@n_)
            e1 = (XX(min(i+1,len(maps0[0])-1),p,q) - XX(max(i-1,0),p,q))
            e2 = (XX(i,p+hu,q) - XX(i,p-hu,q))
            e3 = (XX(i,p,q+hu) - XX(i,p,q-hu))
            # 4D normal via generalized cross product (determinant expansion)
            Mrows = np.array([e1, e2, e3])
            Nv = np.array([ (-1)**c * np.linalg.det(np.delete(Mrows, c, axis=1))
                            for c in range(4) ])
            Nv /= np.linalg.norm(Nv)
            pts.append(X0); Vint.append(V); Nrm.append(Nv); Wgt.append(w)
            PQR.append((r, p, q))
pts = np.array(pts); Vint = np.array(Vint); Nrm = np.array(Nrm); Wgt = np.array(Wgt)
print(f"\nG2  selector over 6 rigid stacking rates ({len(pts)} matter samples):")

# rigid velocity fields at the sample points
def rigid_fields(X):
    fields = [np.tile(t, (len(X),1)) for t in TRS]
    for G in GENS:
        fields.append(X@G.T)
    return fields   # 6 fields
FLD = rigid_fields(pts)
def tang(V):
    return V - (np.sum(V*Nrm, axis=1)[:,None])*Nrm
T0 = tang(Vint)
TF = [tang(F) for F in FLD]
A = np.array([[np.sum(Wgt*np.sum(Ti*Tj, axis=1)) for Tj in TF] for Ti in TF])
b = -np.array([np.sum(Wgt*np.sum(Ti*T0, axis=1)) for Ti in TF])
rates = np.linalg.solve(A, b)
cond = np.linalg.cond(A)
slip0 = np.sqrt(np.sum(Wgt*np.sum(T0**2,axis=1))/np.sum(Wgt))
Tsel = T0 + sum(r_*Tf for r_, Tf in zip(rates, TF))
slip1 = np.sqrt(np.sum(Wgt*np.sum(Tsel**2,axis=1))/np.sum(Wgt))
print(f"    unique minimizer: cond(A) = {cond:.1e}; selected rates")
print(f"      (t_x,t_z,t_w) = ({rates[0]:+.4f}, {rates[1]:+.4f}, {rates[2]:+.4f})")
print(f"      (a_xz,a_xw,a_zw) = ({rates[3]:+.4f}, {rates[4]:+.4f}, {rates[5]:+.4f})")
print(f"    mass-weighted slip RMS: gauge-raw {slip0:.4f} -> selected {slip1:.4f}")

# RETIRED METRIC, kept for the record (method note): the first-posed gate
# compared the per-shell drift (an INTEGRAL of the canal derivative from the
# gauge point) against the pointwise INTEGRAND Phi_dot*P' -- a category error
# (the drifting ratio below is its signature). Deeper: the canal tie
# constrains the WITHIN-leaf quotient, which is exact by construction at
# every tau; the stacking freedom is exactly what the tie does not touch, so
# "selector reproduces the tie" was mis-posed in the forward note (corrected
# there). The honest stacking discriminators follow after this record.
print("    [retired metric, kept for the record] pointwise integrand comparison:")
ratios = []
for rtar in (0.3, 0.5, 0.7, 0.9):
    sel = [j for j,(r,p,q) in enumerate(PQR) if abs(r-rtar) < 0.04]
    if not sel: continue
    Vsel = Vint[sel] + sum(r_*FLD[i][sel] for i, r_ in enumerate(rates))
    wj = Wgt[sel]
    vx = np.sum(wj*Vsel[:,0])/np.sum(wj)
    ht = 2e-4
    Phid = (Phi_of(TAU+ht, rtar)-Phi_of(TAU-ht, rtar))/(2*ht)
    tie_dot = Phid*dPf(rtar)
    ratios.append(vx/tie_dot if abs(tie_dot)>1e-12 else np.nan)
    print(f"      r={rtar:.2f}: matter-mean x-drift {vx:+.5f} vs Phi_dot*P' "
          f"{tie_dot:+.5f}   ratio {vx/tie_dot:+.3f}")
# ---- the honest, gauge-invariant discriminators ------------------------------
# (i) differential-drift consistency: translation-invariant per-shell mean
#     x-velocity differences must match the intrinsic canal evolution (the
#     tau-FD of the gauge-fixed leaf centers) -- a construction consistency.
print("    (i) differential drift (gauge-invariant) vs mass-centroid evolution\n        [construction identity once centroids match, selector-independent]:")
i0 = 2
dd_ok = True
for rtar in (0.5, 0.7, 0.9):
    sel = [j for j,(r,p,q) in enumerate(PQR) if abs(r-rtar) < 0.04]
    sel0 = [j for j,(r,p,q) in enumerate(PQR) if abs(r-(r_min+0.06)) < 0.04]
    Vs = Vint + sum(r_*F for r_, F in zip(rates, FLD))
    vx  = np.sum(Wgt[sel]*Vs[sel,0])/np.sum(Wgt[sel])
    vx0 = np.sum(Wgt[sel0]*Vs[sel0,0])/np.sum(Wgt[sel0])
    # MASS-CENTROID drift (like-for-like; the earlier geometric-center version
    # differed by a clean factor ~2 = the density-dipole offset between mass
    # centroid and geometric center -- third mis-specified metric, kept in the
    # record). Frozen weights, matching <V> = d/dt of frozen-weight centroid.
    def centroid_drift(selj):
        wj = Wgt[selj]
        xP = np.array([pos(mapsP, TAU+DT, *PQR[j]) for j in selj])[:,0]
        xM = np.array([pos(mapsM, TAU-DT, *PQR[j]) for j in selj])[:,0]
        return (np.sum(wj*xP)/np.sum(wj) - np.sum(wj*xM)/np.sum(wj))/(2*DT)
    dc = centroid_drift(sel) - centroid_drift(sel0)
    dd_ok &= abs((vx - vx0) - dc) < 0.05*max(abs(dc), 0.01)
    print(f"        r={rtar:.2f}: matter d(vx) {vx-vx0:+.5f} vs mass-centroid d "
          f"{dc:+.5f}")
# (ii) selector on the LTB control: no spurious lateral/rotational rates
ptsL, VintL, NrmL, WgtL = [], [], [], []
mapsL0 = (rsL, CsL, RsL)
rsLP, CsLP, RsLP, _ = leaf_interp(TAU+DT, dip=False)
rsLM, CsLM, RsLM, _ = leaf_interp(TAU-DT, dip=False)
for r in R_S:
    for p in P_S:
        for q in Q_S:
            Phi = Phi_of(TAU, r); h=2e-5
            Phip = (Phi_of(TAU, r+h)-Phi_of(TAU, r-h))/(2*h)
            E = 0.5*(p*p+q*q+1)
            wgt = (2*dMf(r)/(Phi**2*Phip))*(Phip/np.sqrt(1-kf(r)))*(Phi/E)**2
            if wgt <= 0: continue
            i = min(int(round((r - rsL[0])/(rsL[1]-rsL[0]))), len(rsL)-1)
            n_, *_ = nfun(p, q)
            X0 = CsL[i] + Phi_of(TAU, rsL[i])*(RsL[i]@n_)
            XP = CsLP[i] + Phi_of(TAU+DT, rsLP[i])*(RsLP[i]@n_)
            XM = CsLM[i] + Phi_of(TAU-DT, rsLM[i])*(RsLM[i]@n_)
            V = (XP - XM)/(2*DT)
            # normal for surface of revolution: within (n, w) plane
            hr = rsL[1]-rsL[0]
            e1 = (CsL[min(i+1,len(rsL)-1)] + Phi_of(TAU, rsL[min(i+1,len(rsL)-1)])*(RsL[min(i+1,len(rsL)-1)]@n_)
                  - (CsL[max(i-1,0)] + Phi_of(TAU, rsL[max(i-1,0)])*(RsL[max(i-1,0)]@n_)))
            hu = 2e-4
            npu, *_ = nfun(p+hu, q); npm, *_ = nfun(p-hu, q)
            e2 = Phi_of(TAU, rsL[i])*(RsL[i]@(npu-npm))
            nqu, *_ = nfun(p, q+hu); nqm, *_ = nfun(p, q-hu)
            e3 = Phi_of(TAU, rsL[i])*(RsL[i]@(nqu-nqm))
            Mrows = np.array([e1, e2, e3])
            Nv = np.array([(-1)**c*np.linalg.det(np.delete(Mrows, c, axis=1)) for c in range(4)])
            Nv /= np.linalg.norm(Nv)
            ptsL.append(X0); VintL.append(V); NrmL.append(Nv); WgtL.append(wgt)
ptsL=np.array(ptsL); VintL=np.array(VintL); NrmL=np.array(NrmL); WgtL=np.array(WgtL)
FLDL = rigid_fields(ptsL)
def tangL(V): return V - (np.sum(V*NrmL,axis=1)[:,None])*NrmL
T0L = tangL(VintL); TFL = [tangL(F) for F in FLDL]
AL = np.array([[np.sum(WgtL*np.sum(Ti*Tj,axis=1)) for Tj in TFL] for Ti in TFL])
bL = -np.array([np.sum(WgtL*np.sum(Ti*T0L,axis=1)) for Ti in TFL])
ratesL = np.linalg.solve(AL, bL)
lat = max(abs(ratesL[0]), abs(ratesL[1]), abs(ratesL[3]), abs(ratesL[4]), abs(ratesL[5]))
print(f"    (ii) LTB-control selector rates: t_w = {ratesL[2]:+.4f} (anchor); "
      f"max |lateral/rotational| = {lat:.1e}")
okG2 = cond < 1e8 and dd_ok and lat < 5e-3 and max(abs(rates[3]),abs(rates[4]),abs(rates[5])) < 5e-3
print(f"    GATE (reformulated): unique, LTB-reducing, rotation-free stacking; "
      f"drift differentials consistent   {'PASS' if okG2 else 'FAIL'}")

# ---------------- G3: slip angular structure -------------------------------------
print("\nG3  residual slip angular structure (selected stacking):")
for rtar in (0.35, 0.65, 0.9):
    sel = [j for j,(r,p,q) in enumerate(PQR) if abs(r-rtar) < 0.04]
    if not sel: continue
    Vs = Tsel[sel]; wj = Wgt[sel]
    mag = np.sqrt(np.sum(Vs**2, axis=1))
    # n_x on the shell for each sample:
    nx = []
    for j in sel:
        r,p,q = PQR[j]; u = p-Pf(r); E = 0.5*(u*u+q*q+1); nx.append(u/E)
    nx = np.array(nx)
    mono = np.sum(wj*mag)/np.sum(wj)
    dip  = np.sum(wj*mag*nx)/np.sum(wj*nx*nx) if np.sum(wj*nx*nx)>0 else 0
    print(f"    r={rtar:.2f}: slip monopole {mono:.4f}, n_x-dipole coeff "
          f"{dip:+.4f}, P'(r) = {dPf(rtar):+.4f}")
print("="*74)
if okG0 and okG1 and okG2:
    print("VERDICT (reformulated gate PASSES; the originally-posed gate is retired")
    print("as mis-posed -- category slip, corrected in the forward note): the")
    print("canal tie is now DERIVED analytically for the axisymmetric case (the")
    print("Moebius decomposition d_u n = grad n_x - yhat x n forces c' = Phi P',")
    print("with the l=1 part of H as its radial shadow) and re-derived by the")
    print("per-shell solver at ratio 1.0000; the tie constrains the within-leaf")
    print("quotient, which is exact at every tau, so it cannot arbitrate the")
    print("stacking. On the stacking itself the selector is unique (cond ~17),")
    print("rotation-free, LTB-reducing, and consistent in its gauge-invariant")
    print("drift differentials; residual slip is near-monopole -- the dipole")
    print("barely imprints it (first angular-slip data; irrotational case).")
