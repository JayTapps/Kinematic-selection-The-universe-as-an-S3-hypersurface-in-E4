"""x08 -- the fermion version of x02: a massive Dirac field on the unit round S^3.

Setting: Euclidean, one leaf ([E4]/[M]). Round Dirac spectrum +-(k + 3/2), degeneracy (k+1)(k+2) each sign
(matrix cell 37.8, read not re-derived). With j = k + 3/2: D^2 + nu^2 has levels j^2 + nu^2 with total
degeneracy 2 (j^2 - 1/4). F_D(nu) = -sum_j (j^2 - 1/4) ln(j^2 + nu^2), zeta-regularised.

Claims registered before the first run.
  A. F_D(0) = ln2/4 + 3 zeta(3)/(8 pi^2)   (the known value for a Dirac fermion on S^3, Klebanov et al.),
     which in the archive's constants is ln2/4 - 3*(cell 26.7's constant).
  B. dF_D/d(nu^2) = (pi/2nu)(nu^2 + 1/4) tanh(pi nu).
  C. F_D(nu) = F_D(0) + pi (nu^3/3 + nu/4) - 2 pi int_0^nu (t^2 + 1/4)/(e^{2 pi t} + 1) dt  exactly:
     a volume term, one curvature term, and a FERMI integral at beta = 2 pi (the ladder's T = 1/2 pi a).
  D. The whole Fermi integral equals F_D(0), so the constant cancels exactly at large mass, as for the
     scalar: F_D - pi(nu^3/3 + nu/4) -> 0.
  E. The remainder is an alternating sum over windings of a great circle,
     2 pi sum_k (-1)^(k+1) int_nu^inf (t^2 + 1/4) e^{-2 pi k t} dt: the sign (-1)^k per winding.
"""
import mpmath as mp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def F_direct(nu):
    nu = mp.mpmathify(nu)
    q = mp.mpf(3)/2 + 1j*nu
    dZ = (mp.diff(lambda s: mp.zeta(s - 2, q), 0)
          - 2j*nu*mp.diff(lambda s: mp.zeta(s - 1, q), 0)
          - (mp.mpf(1)/4 + nu**2)*mp.diff(lambda s: mp.zeta(s, q), 0))
    return 2*mp.re(dZ)


fermi = lambda nu: 2*mp.pi*mp.quad(lambda t: (t**2 + mp.mpf(1)/4)/(mp.exp(2*mp.pi*t) + 1), [0, nu])
F0_known = mp.log(2)/4 + 3*mp.zeta(3)/(8*mp.pi**2)
F0 = F_direct(0)
print("      F_D(0) =", mp.nstr(F0, 20), "  known =", mp.nstr(F0_known, 20))
gate("A  F_D(0) = ln2/4 + 3 zeta(3)/(8 pi^2)", abs(F0 - F0_known) < mp.mpf(10)**-25)
S1 = -mp.zeta(3)/(8*mp.pi**2)
gate("A  = ln2/4 - 3*(cell 26.7's constant)", abs(F0_known - (mp.log(2)/4 - 3*S1)) < mp.mpf(10)**-35)

for nu in (mp.mpf('0.6'), mp.mpf('1.4')):
    num = mp.diff(lambda x: F_direct(mp.sqrt(x)), nu**2)
    gate(f"B  dF_D/dnu^2 = (pi/2nu)(nu^2+1/4) tanh(pi nu) at nu = {nu}",
         abs(num - mp.pi/(2*nu)*(nu**2 + mp.mpf(1)/4)*mp.tanh(mp.pi*nu)) < mp.mpf(10)**-12)

for nu in (mp.mpf('0.4'), mp.mpf(1), mp.mpf('2.5')):
    d = F_direct(nu)
    f = F0_known + mp.pi*(nu**3/3 + nu/4) - fermi(nu)
    print(f"      nu = {nu}:  direct {mp.nstr(d, 18)}   formula {mp.nstr(f, 18)}")
    gate(f"C  closed form with the Fermi integral at nu = {nu}", abs(d - f) < mp.mpf(10)**-15)

gate("D  the whole Fermi integral equals F_D(0)", abs(fermi(mp.inf) - F0_known) < mp.mpf(10)**-25)
for nu in (mp.mpf(2), mp.mpf(3)):
    R = F_direct(nu) - mp.pi*(nu**3/3 + nu/4)
    series = 2*mp.pi*mp.nsum(lambda k: (-1)**(int(k) + 1)*mp.quad(
        lambda t: (t**2 + mp.mpf(1)/4)*mp.exp(-2*mp.pi*k*t), [nu, mp.inf]), [1, 12])
    print(f"      nu = {nu}:  F_D - local = {mp.nstr(R, 8)}   alternating winding sum = {mp.nstr(series, 8)}")
    gate(f"D,E remainder = alternating sum over windings at nu = {nu}", abs(R - series) < mp.mpf(10)**-14)

print("\nALL PASS" if ok else "\nSOME FAIL")
