import sympy as sp, time
from audit2_b1_core import build, numeq, r, th

A   = 1 + r**2
Phi = r + r**3/sp.Integer(10)
Ap, Php, Phpp = sp.diff(A,r), sp.diff(Phi,r), sp.diff(Phi,r,2)
Q = sp.cancel((A**2-Php**2)/(A**2*Phi**2))
P = sp.cancel((Ap*Php-A*Phpp)/(A**3*Phi))
print("base A=1+r^2, Phi=r+r^3/10   (not round, not LTB, not the doc's profile)")
for v in [sp.Rational(1,2), sp.Rational(1,1), sp.Rational(3,2)]:
    print(f"   r={float(v):.1f}:  Q={float(Q.subs(r,v)):+.5f}   P={float(P.subs(r,v)):+.5f}")

pts=[{r:sp.Rational(7,10), th:sp.Rational(11,10)},
     {r:sp.Rational(3,2),  th:sp.Rational(4,10)},
     {r:sp.Rational(1,4),  th:sp.Rational(23,10)}]

t0=time.time()
for ell in [2,3,4]:
    Y=sp.legendre(ell, sp.cos(th)); Lam=ell*(ell+1)
    res=build(A, Phi, Y, need=[(0,1,0)])
    closed = -sp.Rational(Lam-2,2)*A**3/(Phi*sp.sqrt(A**2-Php**2))*sp.diff(Y,th)
    d=numeq(res['C'][(0,1,0)][1], closed, pts)
    # magnitude for scale
    mag=abs(sp.N(closed.subs(pts[0]),30))
    print(f" ell={ell} Lam={Lam:2d}: |C_rtr - closed| = {d:.3e}   (|closed| = {float(mag):.4f})")
print("elapsed %.1fs"%(time.time()-t0))

# M_1 components, sec 3.3
print()
print("sec 3.3 five M_1 components, generic base, ell=2")
Y=sp.legendre(2, sp.cos(th))
res=build(A, Phi, Y, need=[(0,1,0)])
M=res['M']
exp={(0,0): 2*Y*Php**2/(A**2*Phi**2),
     (0,1): -Php*sp.diff(Y,th)/(A**2*Phi),
     (1,0): -Php*sp.diff(Y,th)/Phi**3,
     (1,1): -sp.diff(Y,th)/(Phi**2*sp.tan(th)) + 2*Y*Phpp/(A**2*Phi) - 2*Y*Ap*Php/(A**3*Phi),
     (2,2): -sp.diff(Y,th,2)/Phi**2 + 2*Y*Phpp/(A**2*Phi) - 2*Y*Ap*Php/(A**3*Phi)}
for k,e in exp.items():
    print(f"   M_1^{k[0]}_{k[1]}: |got-expected| = {numeq(M[k[0]][k[1]][1], e, pts):.2e}")
for i in range(3):
    for j in range(3):
        if (i,j) not in exp:
            v=numeq(M[i][j][1], sp.S(0), pts)
            print(f"   M_1^{i}_{j} (expected 0): {v:.2e}")
