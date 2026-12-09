"""AUDIT 2 / BATCH 5 - item 10: profile curvature = surface gravity, and Z'/rho' -> 1."""
import sympy as sp
r, M, rp, rm = sp.symbols('r M r_+ r_-', positive=True)

def check(name, f, kappa_expected):
    Z2 = sp.simplify(1/f - 1)                       # Z'^2
    kap = sp.simplify(sp.Rational(1,2)*sp.diff(f, r))
    kap_h = sp.simplify(kap.subs(r, rp)) if f.has(rp) else sp.simplify(kap.subs(r, 2*M))
    # near-horizon profile: r = r_h + (kappa/2) Z^2  => curvature at vertex = kappa
    # verify by expanding Z(r) about the horizon
    rh = rp if f.has(rp) else 2*M
    fser = sp.series(f, r, rh, 2).removeO()
    Zp = sp.sqrt(sp.simplify(1/fser))               # near-horizon Z'
    Z = sp.integrate(Zp, r)
    rofZ = sp.solve(sp.Eq(sp.Symbol('Z'), sp.simplify(Z)), r)
    curv = sp.simplify(sp.diff(rofZ[0], sp.Symbol('Z'), 2))
    ratio = sp.limit(sp.sqrt((1-f)/f)/sp.sqrt(1/f), r, rh, '+')
    print(f"{name}")
    print(f"   kappa_surface_gravity      = {sp.simplify(kap_h)}")
    print(f"   profile curvature r''(0)   = {sp.simplify(curv)}")
    print(f"   identical?                   {sp.simplify(curv - kap_h) == 0}")
    print(f"   beta = 2pi/kappa           = {sp.simplify(2*sp.pi/kap_h)}")
    print(f"   lim Z'/rho'                = {ratio}\n")

check("Schwarzschild  f = 1-2M/r", 1 - 2*M/r, 1/(4*M))
check("Reissner-Nordstrom", (r-rp)*(r-rm)/r**2, (rp-rm)/(2*rp**2))
print("Schwarzschild limit of beta_RN (r_-->0, r_+->2M):",
      sp.simplify((4*sp.pi*rp**2/(rp-rm)).subs({rm: 0, rp: 2*M})))
