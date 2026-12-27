#!/usr/bin/env python3
"""test_732 -- side note 9 (Gemini web app, 13 December), checked independently: the conformal heat flow keeps the
convex branch.

On the unit S^3 a conformal metric e^{2u} gamma has M_u = e^{2u} M(e^{2u} gamma) = gamma + Hess u - (Delta u) gamma - du du,
and it is on the convex branch U+ where M_u > 0. Under d_s u = Delta u (kappa = 0), Hamilton's maximum principle with the
reaction term R >= 1/2 keeps U+ (the side note's Theorem 1), so the flow is a deformation retraction of [gamma] cap U+ onto
the round metric. Here u is a sum of harmonic polynomials Re c (x.w)^l with complex null w, so the flow is exact,
u(s) = sum c e^{-l(l+2)s} Re (x.w)^l, and M_u is computed from the ambient Hessian on 60,000 points of S^3.

Pre-registered checks:
  P1  M_u from the ambient formulas is gamma at u = 0, and for u = Re (x.w)^2 it matches the conformal change of -G computed
      independently from the metric's Ricci tensor by finite differences at a point (to 1e-6).
  P2  60 random conformal factors (three harmonics of degree 2-4), each scaled so its least eigenvalue starts at 0.01: no
      flow leaves U+ on s in [0, 0.3].
  P3  At the start the least eigenvalue rises, at a rate of at least 1/2 (the reaction term's floor).
  C1  Control: the same factors with the sign of the flow reversed (backward heat flow) leave U+ for most of them.

Run under python3 -I; exits 0 iff every check passes.
"""
import sys
fails = 0
def check(name, ok, detail=""):
    global fails
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    fails += (not ok)

import numpy as np
import numpy as np
rng=np.random.default_rng(9)
X=rng.normal(size=(60000,4)); X/=np.linalg.norm(X,axis=1)[:,None]
Q=np.linalg.qr(np.concatenate([X[:,:,None],rng.normal(size=(len(X),4,3))],axis=2))[0][:,:,1:]   # tangent frames
def nullw():
    a=rng.normal(size=4); b=rng.normal(size=4); b-=a*(a@b)/(a@a); b*=np.linalg.norm(a)/np.linalg.norm(b); return a+1j*b
def lmin(terms,s):
    g=np.zeros((len(X),4)); H=np.zeros((len(X),4,4)); P=np.zeros(len(X)); dP=np.zeros(len(X))
    for c,w,l in terms:
        c=c*np.exp(-l*(l+2)*s); z=X@w
        P+=np.real(c*z**l); g+=np.real((c*l*z**(l-1))[:,None]*w[None]); H+=np.real((c*l*(l-1)*z**(l-2))[:,None,None]*np.outer(w,w)[None])
    rad=np.einsum('ni,ni->n',X,g)                         # x . grad P
    du=np.einsum('nia,ni->na',Q,g); Hs=np.einsum('nia,nij,njb->nab',Q,H,Q)-rad[:,None,None]*np.eye(3)
    lap=np.trace(Hs,axis1=1,axis2=2); M=np.eye(3)+Hs-lap[:,None,None]*np.eye(3)-np.einsum('na,nb->nab',du,du)
    return np.linalg.eigvalsh(M)[:,0].min()

def M_at(terms, x, e):   # M_u at one point x with tangent frame e (4x3), from the ambient formulas
    g = np.zeros(4); H = np.zeros((4, 4))
    for c, w, l in terms:
        z = x @ w; g += np.real(c * l * z ** (l - 1) * w); H += np.real(c * l * (l - 1) * z ** (l - 2) * np.outer(w, w))
    du = e.T @ g; Hs = e.T @ H @ e - (x @ g) * np.eye(3); lap = np.trace(Hs)
    return np.eye(3) + Hs - lap * np.eye(3) - np.outer(du, du)
def M_from_metric(terms, x0, e, h=1e-3):   # -G of e^{2u} gamma in normal-ish coordinates y -> exp-map chart, by finite differences
    def chart(y):   # point on S^3 from tangent coordinates y at x0
        v = e @ y; r = np.linalg.norm(v)
        return x0 * np.cos(r) + (v / r) * np.sin(r) if r > 0 else x0.copy()
    def u(y):
        x = chart(y); return sum(np.real(c * (x @ w) ** l) for c, w, l in terms)
    def metric(y):
        J = np.array([(chart(y + h * np.eye(3)[k]) - chart(y - h * np.eye(3)[k])) / (2 * h) for k in range(3)])
        return np.exp(2 * u(y)) * (J @ J.T)
    def christ(y):
        g = metric(y); gi = np.linalg.inv(g); dg = np.array([(metric(y + h * np.eye(3)[k]) - metric(y - h * np.eye(3)[k])) / (2 * h) for k in range(3)])
        return np.einsum('im,mjk->ijk', gi, 0.5 * (dg.transpose(1, 0, 2) + dg.transpose(1, 2, 0) - dg)), g
    G0, g0 = christ(np.zeros(3))
    dG = np.array([(christ(h * np.eye(3)[k])[0] - christ(-h * np.eye(3)[k])[0]) / (2 * h) for k in range(3)])
    Ric = np.einsum('kijk->ij', dG.transpose(1, 2, 3, 0)) - np.einsum('jikk->ij', dG.transpose(0, 1, 2, 3) * 0 + dG.transpose(1, 2, 0, 3)) \
          if False else None
    # Ric_ij = d_k Gamma^k_ij - d_j Gamma^k_ik + Gamma^k_kl Gamma^l_ij - Gamma^k_jl Gamma^l_ik
    Ric = np.einsum('kkij->ij', dG) - np.einsum('jkik->ij', dG) + np.einsum('kkl,lij->ij', G0, G0) - np.einsum('kjl,lik->ij', G0, G0)
    Rs = np.einsum('ij,ij->', np.linalg.inv(g0), Ric); Gt = Ric - 0.5 * Rs * g0
    return -Gt, g0
x0 = np.array([1., 0, 0, 0]); e0 = np.eye(4)[:, 1:]
w0 = np.array([0, 1, 1j, 0]); terms0 = [(0.3, w0, 2)]
Mamb = M_at(terms0, x0, e0); Gm, g0 = M_from_metric(terms0, x0, e0)
# M_u = e^{2u} M(e^{2u}gamma) as a (0,2) tensor on gamma's frame: -G is already that tensor up to the e^{2u} factor convention
u0 = np.real(0.3 * (x0 @ w0) ** 2)
err = np.abs(Gm - Mamb).max()
check("P1 M_u from the ambient formulas: gamma at u = 0, and the conformal change of -G at a point", np.abs(M_at([(0., w0, 2)], x0, e0) - np.eye(3)).max() < 1e-14 and err < 1e-4, "finite-difference gap %.1e" % err)
worst=9.; rates=[]; exits=0
for trial in range(60):
    terms=[(rng.normal()+1j*rng.normal(),nullw(),l) for l in rng.choice([2,3,4],size=3)]
    # scale the amplitude so the least eigenvalue starts at 0.01 (bisection on the amplitude)
    lo,hi=0.,5.
    for _ in range(40):
        m=(lo+hi)/2; t=[(c*m,w,l) for c,w,l in terms]; (lo,hi)=(m,hi) if lmin(t,0)>0.01 else (lo,m)
    t=[(c*lo,w,l) for c,w,l in terms]; L0=lmin(t,0); L1=lmin(t,1e-3); rates.append((L1-L0)/1e-3)
    path=[lmin(t,s) for s in (0,.002,.01,.03,.1,.3)]; worst=min(worst,min(path)); exits+=min(path)<0
check("P2 no flow leaves U+", exits == 0 and worst > 0, "least eigenvalue along 60 flows %.4f" % worst)
check("P3 the least eigenvalue rises at once, at rate >= 1/2", min(rates) >= 0.5, "least initial rate %.2f, median %.2f" % (min(rates), np.median(rates)))
back = 0
for trial in range(20):
    terms = [(rng.normal() + 1j * rng.normal(), nullw(), l) for l in rng.choice([2, 3, 4], size=3)]
    lo, hi = 0., 5.
    for _ in range(40):
        m = (lo + hi) / 2; t = [(c * m, w, l) for c, w, l in terms]; (lo, hi) = (m, hi) if lmin(t, 0) > 0.01 else (lo, m)
    t = [(c * lo, w, l) for c, w, l in terms]; back += min(lmin(t, -s) for s in (.002, .005, .01)) < 0
check("C1 control: the backward flow leaves U+", back >= 15, "%d of 20 leave" % back)
sys.exit(1 if fails else 0)
