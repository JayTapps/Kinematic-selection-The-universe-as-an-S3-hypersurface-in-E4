"""
verify_weyl_floor2.py -- convention-free exact check of the floor-mode
linearized Weyl on S^n (n=3 control: must vanish; n=4: the Grok claims).
First-order pair arithmetic (every field = (zeroth, first) in eps), point
substitution before curvature assembly -> exact rational arithmetic only.
"""
import sympy as sp
from itertools import product

def run(n):
    ys = sp.symbols(f'y1:{n+1}', real=True)
    rho = sum(y**2 for y in ys)
    X = [2*y/(1+rho) for y in ys] + [(1-rho)/(1+rho)]
    e1 = [sp.diff(X[0], y) for y in ys]
    e2 = [sp.diff(X[1], y) for y in ys]
    conf = 4/(1+rho)**2
    g  = [[conf if i==j else sp.Integer(0) for j in range(n)] for i in range(n)]
    h  = [[e1[i]*e2[j] + e2[i]*e1[j] for j in range(n)] for i in range(n)]
    ginv0 = [[1/conf if i==j else sp.Integer(0) for j in range(n)] for i in range(n)]
    ginv1 = [[-h[i][j]/conf**2 for j in range(n)] for i in range(n)]   # -(g^-1 h g^-1)

    # Christoffels as pairs (order 0, order 1)
    dg0 = [[[sp.diff(g[i][j], yk) for yk in ys] for j in range(n)] for i in range(n)]
    dg1 = [[[sp.diff(h[i][j], yk) for yk in ys] for j in range(n)] for i in range(n)]
    def Gam_pair(l, i, j):
        s0 = sp.Integer(0); s1 = sp.Integer(0)
        for m in range(n):
            br0 = dg0[m][i][j] + dg0[m][j][i] - dg0[i][j][m]
            br1 = dg1[m][i][j] + dg1[m][j][i] - dg1[i][j][m]
            s0 += ginv0[l][m]*br0
            s1 += ginv0[l][m]*br1 + ginv1[l][m]*br0
        return s0/2, s1/2
    G0 = {}; G1 = {}
    for l,i,j in product(range(n), repeat=3):
        if i <= j:
            a,b = Gam_pair(l,i,j); G0[(l,i,j)]=a; G1[(l,i,j)]=b
    def gG0(l,i,j): return G0[(l,i,j)] if i<=j else G0[(l,j,i)]
    def gG1(l,i,j): return G1[(l,i,j)] if i<=j else G1[(l,j,i)]

    pts = [sp.Rational(1,3), sp.Rational(1,5), sp.Rational(1,7),
           sp.Rational(1,11), sp.Rational(1,13)][:n]
    sub = dict(zip(ys, pts))
    # derivatives of Gamma, then substitute the point everywhere
    dG0 = {}; dG1 = {}
    for (l,i,j), v in G0.items():
        dG0[(l,i,j)] = [sp.cancel(sp.diff(v, yk)).subs(sub) for yk in ys]
        dG1[(l,i,j)] = [sp.cancel(sp.diff(G1[(l,i,j)], yk)).subs(sub) for yk in ys]
    G0p = {k: sp.nsimplify(v.subs(sub)) for k,v in G0.items()}
    G1p = {k: sp.nsimplify(v.subs(sub)) for k,v in G1.items()}
    def pG0(l,i,j): return G0p[(l,i,j)] if i<=j else G0p[(l,j,i)]
    def pG1(l,i,j): return G1p[(l,i,j)] if i<=j else G1p[(l,j,i)]
    def pdG0(l,i,j,k): return dG0[(l,i,j)][k] if i<=j else dG0[(l,j,i)][k]
    def pdG1(l,i,j,k): return dG1[(l,i,j)][k] if i<=j else dG1[(l,j,i)][k]
    gp  = [[sp.nsimplify(g[i][j].subs(sub)) for j in range(n)] for i in range(n)]
    hp  = [[sp.nsimplify(h[i][j].subs(sub)) for j in range(n)] for i in range(n)]
    gi0 = [[sp.nsimplify(ginv0[i][j].subs(sub)) for j in range(n)] for i in range(n)]
    gi1 = [[sp.nsimplify(ginv1[i][j].subs(sub)) for j in range(n)] for i in range(n)]

    # Riemann up, pairs: R^l_{ijk} = d_j G^l_ik - d_k G^l_ij + G^l_jm G^m_ik - G^l_km G^m_ij
    def Rup(l,i,j,k):
        r0 = pdG0(l,i,k,j) - pdG0(l,i,j,k)
        r1 = pdG1(l,i,k,j) - pdG1(l,i,j,k)
        for m in range(n):
            r0 += pG0(l,j,m)*pG0(m,i,k) - pG0(l,k,m)*pG0(m,i,j)
            r1 += (pG0(l,j,m)*pG1(m,i,k) + pG1(l,j,m)*pG0(m,i,k)
                   - pG0(l,k,m)*pG1(m,i,j) - pG1(l,k,m)*pG0(m,i,j))
        return r0, r1
    RU0 = {}; RU1 = {}
    for l,i,j,k in product(range(n), repeat=4):
        if j < k:
            a,b = Rup(l,i,j,k); RU0[(l,i,j,k)]=a; RU1[(l,i,j,k)]=b
    def rup(l,i,j,k):
        if j==k: return sp.Integer(0), sp.Integer(0)
        if j<k:  return RU0[(l,i,j,k)], RU1[(l,i,j,k)]
        a,b = RU0[(l,i,k,j)], RU1[(l,i,k,j)]; return -a, -b
    # lowered pairs: R_{lijk} = (g + eps h)_lm R^m
    def Rlow(l,i,j,k):
        a0 = sp.Integer(0); a1 = sp.Integer(0)
        for m in range(n):
            u0,u1 = rup(m,i,j,k)
            a0 += gp[l][m]*u0
            a1 += gp[l][m]*u1 + hp[l][m]*u0
        return a0, a1
    RL0 = {}; RL1 = {}
    for l,i,j,k in product(range(n), repeat=4):
        if j < k:
            RL0[(l,i,j,k)], RL1[(l,i,j,k)] = Rlow(l,i,j,k)
    def rl(l,i,j,k):
        if j==k: return sp.Integer(0), sp.Integer(0)
        if j<k:  return RL0[(l,i,j,k)], RL1[(l,i,j,k)]
        a,b = RL0[(l,i,k,j)], RL1[(l,i,k,j)]; return -a, -b

    # Ricci pairs: Ric_ij = (ginv)_lk R_{likj}
    def ric(i,j):
        a0 = sp.Integer(0); a1 = sp.Integer(0)
        for l in range(n):
            for k in range(n):
                u0,u1 = rl(l,i,k,j)   # R_{l i k j}? contraction: Ric_ij = g^{lk} R_{likj}
                a0 += gi0[l][k]*u0
                a1 += gi0[l][k]*u1 + gi1[l][k]*u0
        return sp.nsimplify(a0), sp.nsimplify(a1)
    RIC0 = [[None]*n for _ in range(n)]; RIC1 = [[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            RIC0[i][j], RIC1[i][j] = ric(i,j)
    # scalar pairs
    S0 = sp.Integer(0); S1 = sp.Integer(0)
    for i in range(n):
        for j in range(n):
            S0 += gi0[i][j]*RIC0[i][j]
            S1 += gi0[i][j]*RIC1[i][j] + gi1[i][j]*RIC0[i][j]
    S0 = sp.nsimplify(S0); S1 = sp.nsimplify(S1)

    # background controls
    # max symmetry: R0_{lijk} = conf-normalized (g_lj g_ik - g_lk g_ij)
    ok_bg = all(sp.simplify(rl(l,i,j,k)[0] - (gp[l][j]*gp[i][k] - gp[l][k]*gp[i][j])) == 0
                for l,i,j,k in [(0,1,0,1),(0,2,0,2),(1,2,1,2)])
    trh = sp.simplify(sum(gi0[i][j]*hp[i][j] for i in range(n) for j in range(n)))
    ok_S1 = sp.simplify(S1) == 0   # deltaR must vanish on TT

    # deltaRic multiplier
    mus = set()
    for i in range(n):
        for j in range(n):
            if hp[i][j] != 0:
                mus.add(sp.nsimplify(sp.cancel(RIC1[i][j]/hp[i][j])))

    # Weyl pairs
    def weyl1(l,i,j,k):
        _, r1 = rl(l,i,j,k)
        t1 = r1
        t1 -= (gp[l][j]*RIC1[i][k] + hp[l][j]*RIC0[i][k]
               - gp[l][k]*RIC1[i][j] - hp[l][k]*RIC0[i][j]
               - gp[i][j]*RIC1[l][k] - hp[i][j]*RIC0[l][k]
               + gp[i][k]*RIC1[l][j] + hp[i][k]*RIC0[l][j])/(n-2)
        t1 += (S1*(gp[l][j]*gp[i][k] - gp[l][k]*gp[i][j])
               + S0*(gp[l][j]*hp[i][k] + hp[l][j]*gp[i][k]
                     - gp[l][k]*hp[i][j] - hp[l][k]*gp[i][j]))/((n-1)*(n-2))
        return sp.nsimplify(sp.cancel(t1))
    conf0 = gp[0][0]
    f2 = 1/conf0          # frame factor squared per index pair
    normW2 = sp.Integer(0)
    for l,i,j,k in product(range(n), repeat=4):
        if j < k:
            w = weyl1(l,i,j,k)
            normW2 += 2*(w*f2**2)**2   # factor 2 for the j>k mirror
    normW2 = sp.nsimplify(normW2)
    dW1212 = sp.nsimplify(weyl1(0,1,0,1)*f2**2)
    dR1212 = sp.nsimplify(rl(0,1,0,1)[1]*f2**2)
    h12f   = sp.nsimplify(hp[0][1]*f2)
    return dict(ok_bg=ok_bg, trh=trh, ok_S1=ok_S1, mu=mus,
                dW=dW1212, dR=dR1212, h12=h12f, N2=normW2)

for n in (3, 4):
    r = run(n)
    print(f"=== n = {n} ===")
    print(f"  background max-symmetric: {r['ok_bg']};  tr h = {r['trh']};  "
          f"deltaR_scalar = 0: {r['ok_S1']}")
    print(f"  deltaRic = mu*h, mu = {r['mu']}")
    print(f"  frame probe: h_12 = {r['h12']},  dR_1212 = {r['dR']},  dW_1212 = {r['dW']}")
    print(f"  |deltaW|^2 = {r['N2']}")
    if n == 3:
        print(f"  3D CONTROL (Weyl must vanish identically): "
              f"{'PASS' if r['N2'] == 0 else 'FAIL'}")
    else:
        print(f"  n=4 verdicts: deltaW nonzero? {'YES' if r['N2'] != 0 else 'NO'}")
        if r['dR'] != 0:
            print(f"  ratio dW_1212/dR_1212 = {sp.nsimplify(r['dW']/r['dR'])}")
        print(f"  per-unit-h numbers to compare with Grok note 1 "
              f"(claims dR=1/2, dW=1/4): dR/h12 = {sp.nsimplify(r['dR']/r['h12'])}, "
              f"dW/h12 = {sp.nsimplify(r['dW']/r['h12'])}")
