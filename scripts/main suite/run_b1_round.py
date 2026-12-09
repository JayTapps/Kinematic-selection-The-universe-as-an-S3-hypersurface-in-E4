import sympy as sp, time
from audit2_b1_core import build, numeq, r, th

t0=time.time()
print("ROUND BASE  A=1, Phi=sin r  -- full sec.4a residual")
pts=[{r:sp.Rational(7,10), th:sp.Rational(11,10)},
     {r:sp.Rational(21,10), th:sp.Rational(4,10)},
     {r:sp.Rational(13,10), th:sp.Rational(23,10)}]
for ell in [0,1,2,3]:
    Y=sp.legendre(ell, sp.cos(th)); Lam=ell*(ell+1)
    res=build(sp.S(1), sp.sin(r), Y)
    C=res['C']
    e_rtr=-sp.Rational(Lam-2,2)*sp.diff(Y,th)/sp.sin(r)**2
    e_tpp=-sp.Rational(Lam-2,2)*sp.sin(th)**2*sp.diff(Y,th)
    d1=numeq(C[(0,1,0)][1], e_rtr, pts)
    d2=numeq(C[(1,2,2)][1], e_tpp, pts)
    d3=numeq(C[(0,1,1)][1], sp.S(0), pts)
    d4=numeq(C[(0,2,2)][1], sp.S(0), pts)
    d5=numeq(C[(0,1,2)][1], sp.S(0), pts)
    d6=numeq(C[(1,2,0)][1], sp.S(0), pts)
    d7=numeq(C[(0,2,1)][1], sp.S(0), pts)
    mx=max(abs(sp.N(C[(a,b,c)][1].subs(pts[0]),30)) for a in range(3) for b in range(3) for c in range(3))
    print(f" ell={ell} Lam={Lam:2d} | C_rtr-exp={d1:.2e} C_tpp-exp={d2:.2e} C_rtt={d3:.2e} C_rpp={d4:.2e} C_rtp={d5:.2e} C_tpr={d6:.2e} C_rpt={d7:.2e} | max|C|={float(mx):.2e}")
print("elapsed %.1fs"%(time.time()-t0))
