"""x02 -- lead 2.5: the free energy of a massive scalar on the unit round S^3, in the stage variable.

Setting: all Euclidean, on one leaf ([E4]/[M]); no reconstruction used.
Operator: -Delta + 1 + nu^2 on the unit S^3, eigenvalues n^2 + nu^2, multiplicity n^2 (n = 1, 2, ...).
  nu = 0      is the stage operator D_0 = -Delta + 1.
  nu = i/2    is the leaf's conformal scalar (xi = 1/8), eigenvalues n^2 - 1/4.
F(nu) = (1/2) sum n^2 ln(n^2 + nu^2), zeta-regularised.

Claims registered before the first run:
  A. F(0) = zeta(3)/(4 pi^2) = -zeta'(-2): minus twice cell 26.7's one-leaf constant.
  B. dF/d(nu^2) = -(pi/4) nu coth(pi nu).
  C. F(nu) = zeta(3)/(4 pi^2) - (pi/6) nu^3 - pi * int_0^nu t^2/(e^{2 pi t} - 1) dt   exactly.
     The middle term is -(nu^3/12 pi) * W_0 (W_0 = 2 pi^2): a pure volume-rung term.
     The last is a Bose integral at beta = 2 pi, i.e. at the ladder's T = 1/(2 pi a), a = 1.
  D. As nu -> infinity the Bose integral tends to zeta(3)/(4 pi^2), so the constant cancels exactly and
     F + (pi/6) nu^3 -> 0, with remainder ~ (nu^2/2) e^{-2 pi nu}.
  E. Continued to nu = i/2, formula C gives Klebanov-Pufu-Safdi's ln2/8 - 3 zeta(3)/(16 pi^2).

Added after A-E ran (all passed first run), registered before its own run:
  F. The remainder is exactly sum_k g(k, u) e^{-2 k pi^2/u} at u = pi/nu, with
     g(k, u) = pi^2/(2 k u^2) + 1/(2 k^2 u) + 1/(4 pi^2 k^3):
     the same kernel, term by term, as derivation 86.4's remainder of the two-leaf shared information,
     R(u) = -sum_m sigma_3(m) g(m, u) e^{-2 m pi^2/u}, with weight 1 in place of -sigma_3(m).
"""
import mpmath as mp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def F_direct(nu):
    """Zeta-regularised (1/2) sum n^2 ln(n^2+nu^2) via ln(n+i nu) + ln(n-i nu) and Hurwitz zeta."""
    nu = mp.mpmathify(nu)
    if nu == 0:
        return -mp.zeta(-2, 1, 1)
    q = 1 + 1j*nu
    dZp = (mp.diff(lambda s: mp.zeta(s - 2, q), 0)
           - 2j*nu*mp.diff(lambda s: mp.zeta(s - 1, q), 0)
           - nu**2*mp.diff(lambda s: mp.zeta(s, q), 0))
    return -mp.re(dZp)            # F = -(1/2)(Zp' + conj) = -Re Zp'


def bose(nu):
    return mp.pi*mp.quad(lambda t: t**2/mp.expm1(2*mp.pi*t), [0, nu])


def F_formula(nu):
    return mp.zeta(3)/(4*mp.pi**2) - mp.pi/6*nu**3 - bose(nu)


z3 = mp.zeta(3)/(4*mp.pi**2)

# A
gate("A  F(0) = zeta(3)/(4 pi^2) = -zeta'(-2)", abs(F_direct(0) - z3) < mp.mpf(10)**-30)
gate("A  = -2 * (cell 26.7's constant -zeta(3)/(8 pi^2))", abs(z3 + 2*(-mp.zeta(3)/(8*mp.pi**2))) < mp.mpf(10)**-35)

# B
for nu in (mp.mpf('0.7'), mp.mpf('1.5')):
    num = mp.diff(lambda x: F_direct(mp.sqrt(x)), nu**2)
    gate(f"B  dF/dnu^2 = -(pi/4) nu coth(pi nu) at nu = {nu}",
         abs(num + mp.pi/4*nu*mp.coth(mp.pi*nu)) < mp.mpf(10)**-12)

# C
for nu in (mp.mpf('0.3'), mp.mpf('1'), mp.mpf('2.5')):
    d, f = F_direct(nu), F_formula(nu)
    print(f"      nu = {nu}:  direct {mp.nstr(d, 18)}   formula {mp.nstr(f, 18)}")
    gate(f"C  closed form at nu = {nu}", abs(d - f) < mp.mpf(10)**-15)

# D
gate("D  int_0^inf t^2/(e^{2 pi t}-1) dt * pi = zeta(3)/(4 pi^2)",
     abs(mp.pi*mp.quad(lambda t: t**2/mp.expm1(2*mp.pi*t), [0, mp.inf]) - z3) < mp.mpf(10)**-25)
for nu in (mp.mpf(2), mp.mpf(3), mp.mpf(4)):
    R = F_direct(nu) + mp.pi/6*nu**3
    lead = (nu**2/2 + nu/(2*mp.pi) + 1/(4*mp.pi**2))*mp.exp(-2*mp.pi*nu)
    print(f"      nu = {nu}:  F + (pi/6)nu^3 = {mp.nstr(R, 8)}   leading remainder {mp.nstr(lead, 8)}")
    gate(f"D  remainder is exponentially small at nu = {nu}", abs(R/lead - 1) < mp.mpf('0.01'))

# E
nu_c = mp.mpc(0, mp.mpf(1)/2)
bose_c = mp.pi*mp.quad(lambda y: (1j*y)**2/mp.expm1(2*mp.pi*1j*y)*1j, [0, mp.mpf(1)/2])
F_c = z3 - mp.pi/6*nu_c**3 - bose_c
F_kps = mp.log(2)/8 - 3*mp.zeta(3)/(16*mp.pi**2)
print("      continued to nu = i/2:", mp.nstr(F_c, 18), "  KPS:", mp.nstr(F_kps, 18))
gate("E  formula C at nu = i/2 is real and equals ln2/8 - 3 zeta(3)/(16 pi^2)",
     abs(mp.im(F_c)) < mp.mpf(10)**-20 and abs(mp.re(F_c) - F_kps) < mp.mpf(10)**-20)

# F
def g(k, u):
    return mp.pi**2/(2*k*u**2) + 1/(2*k**2*u) + 1/(4*mp.pi**2*k**3)

for nu in (mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)):
    u = mp.pi/nu
    series = mp.nsum(lambda k: g(k, u)*mp.exp(-2*k*mp.pi**2/u), [1, mp.inf])
    R = F_direct(nu) + mp.pi/6*nu**3
    gate(f"F  remainder = sum_k g(k,u) e^(-2k pi^2/u), u = pi/nu, at nu = {nu}", abs(R - series) < mp.mpf(10)**-15)

print("\nALL PASS" if ok else "\nSOME FAIL")
