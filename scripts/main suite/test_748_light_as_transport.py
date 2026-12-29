#!/usr/bin/env python3
"""test_748 (o51): cells 18.10 and 3.10 (derivation §114.5): the four-dimensional 2-form as transport.

F is Maxwell's 2-form in E^4, F = f+ + f- (self-dual and anti-self-dual parts), e = |F|^2/4 = |f+|^2 + |f-|^2 its density, and
F F^T = e 1 + T with T the stress. On the turned side E and B are real fields, u = (E^2 + B^2)/2, S = E x B.

P1  T^2 = tau^2 1 with tau = 2|f+||f-| (Rainich). So a field's density moves at most at |f+| + |f-| for each |A'|: zero stress is test_746's case.
P2  the turn (E -> iE) carries tau^2 to u^2 - |S|^2. The E^4 stress is light's clock.
P3  so light's energy flow obeys the four-speed budget: (|S|/u)^2 + (tau/u)^2 = 1, and it goes at c exactly where tau = 0.
P4  two equal beams crossing at angle theta: the whole of the light moves at cos(theta/2) and keeps sin(theta/2) for the advance.
P5  statics: Gauss's law is the continuity equation of transport and E the current from + to -. A closed leaf is neutral because
    transport needs equal masses. The electrostatic energy of a small pattern is its transport cost: level n, a^2/(n^2 - 1).
P6  for a charge and its opposite at the antipode the Coulomb field runs along the shortest paths: int |E| = q pi a = q W1.
P7  the wall |grad f| <= 1 is the constraint in Kantorovich and Rubinstein's formula, so the most a walled lift can couple to a neutral
    pattern is its W1.
P8  on a strongly coupled lattice the flux costs its length, so the energy is W1 (string); a free field costs its square (Coulomb).
C1  control: a charged leaf has no static field.   C2  control: P1 fails for a 2-form in five dimensions.
C3  control: a photon with mass breaks P1.
"""
import numpy as np, sympy as sp, random, itertools
from scipy.optimize import linprog, linear_sum_assignment
from scipy.integrate import quad
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
random.seed(11); R = lambda: sp.Rational(random.randint(-9, 9), random.randint(1, 5))
def Fm(E, B): return sp.Matrix(4, 4, lambda m, n: (sum(sp.LeviCivita(m, n, k)*B[k] for k in range(3)) if m < 3 and n < 3 else (E[m] if n == 3 and m < 3 else (-E[n] if m == 3 and n < 3 else 0))))
def stress(F, D): e = sum(x**2 for x in F)/4; return e, sp.expand(F*F.T - e*sp.eye(D))
E = sp.symbols('E1:4'); B = sp.symbols('B1:4'); F = Fm(E, B); e, T = stress(F, 4)
E2, B2, EB = sum(x**2 for x in E), sum(x**2 for x in B), sum(x*y for x, y in zip(E, B)); tau2 = e**2 - EB**2
fp, fm = [(b + x)/2 for x, b in zip(E, B)], [(b - x)/2 for x, b in zip(E, B)]; n2 = lambda v: sum(x**2 for x in v)
check("P1a T^2 = tau^2 1 and tau = 2|f+||f-|", (T*T - tau2*sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4) and sp.expand(4*n2(fp)*n2(fm) - tau2) == 0 and sp.expand(n2(fp) + n2(fm) - e) == 0)
check("P1b e + tau = (|f+| + |f-|)^2 bounds |F a|^2/|a|^2, and is reached", all(abs(max(np.linalg.eigvalsh(np.array((F*F.T).subs(s), float))) - (np.sqrt(float(n2(fp).subs(s))) + np.sqrt(float(n2(fm).subs(s))))**2) < 1e-9 for s in [dict(zip(E + B, [R() for _ in range(6)])) for _ in range(5)]))
S = sp.Matrix(E).cross(sp.Matrix(B)); u = (E2 + B2)/2; turned = tau2.subs({x: sp.I*x for x in E}, simultaneous=True)
check("P2 the turn carries tau^2 to u^2 - |S|^2", sp.expand(turned - (u**2 - S.dot(S))) == 0 and sp.expand(turned - (E2 - B2)**2/4 - EB**2) == 0)
nul = {**dict(zip(E, (3, 0, 0))), **dict(zip(B, (0, 3, 0)))}
check("P3 the budget: v^2 + (tau/u)^2 = 1, with v = 1 for a plane wave", sp.simplify((S.dot(S) + turned)/u**2 - 1) == 0 and turned.subs(nul) == 0 and (S.dot(S)/u**2).subs(nul) == 1)
# P4: two circular beams of equal strength, directions k1, k2 at angle theta, averaged over the crossing region: cross terms average out
th = sp.symbols('theta', positive=True); k1, k2 = sp.Matrix([sp.sin(th/2), 0, sp.cos(th/2)]), sp.Matrix([-sp.sin(th/2), 0, sp.cos(th/2)]); P = k1 + k2
check("P4 crossing beams move at cos(theta/2) and keep sin(theta/2)", sp.simplify(P.dot(P)/4 - sp.cos(th/2)**2) == 0 and sp.simplify(1 - P.dot(P)/4 - sp.sin(th/2)**2) == 0)

# P5: zonal pattern rho = rho0 (1 + eps Z_n) on the unit S^3, exact W2 along meridians against the electrostatic energy
def w2(n, eps, M=400001):
    c = np.linspace(0, np.pi, M); Z = np.where((c > 1e-9) & (c < np.pi - 1e-9), np.sin(n*c)/np.where(np.sin(c) == 0, 1, np.sin(c)), n*np.where(c < 1, 1, (-1)**(n - 1)))
    w0 = np.sin(c)**2*2/np.pi; w1 = w0*(1 + eps*Z); h = c[1] - c[0]; C = lambda w: np.concatenate([[0], np.cumsum((w[1:] + w[:-1])/2)])*h
    F0, F1 = C(w0), C(w1); q = (np.arange(200000) + .5)/200000; return ((np.interp(q, F0/F0[-1], c) - np.interp(q, F1/F1[-1], c))**2).mean()/eps**2
rat = [w2(n, 1e-3)*(n*n - 1) for n in (2, 3, 4, 5)]                      # <Z_n^2> = 1, so W2^2 = eps^2/(n^2 - 1); and U = (1/2) sum |q_n|^2 a^2/(n^2 - 1)
check("P5a W2^2 of a small pattern is <(drho/rho)^2>/(n^2 - 1), so U = rho0 M W2^2/2 with M the background's total", max(abs(r - 1) for r in rat) < 3e-3, [f"{r:.4f}" for r in rat])
a, q, c = sp.symbols('a q chi', positive=True); Ef = q/(4*sp.pi*a**2*sp.sin(c)**2)
check("P6 charge and opposite charge at the antipode: int |E| = q pi a = q W1", sp.integrate(sp.simplify(Ef*4*sp.pi*a**3*sp.sin(c)**2), (c, 0, sp.pi)) == q*sp.pi*a)

# P7: random neutral pattern of points on S^3
rng = np.random.default_rng(2); X = rng.normal(size=(12, 4)); X /= np.linalg.norm(X, axis=1)[:, None]; d = np.arccos(np.clip(X@X.T, -1, 1)); m = rng.random(12); m[6:] *= m[:6].sum()/m[6:].sum(); sg = np.r_[m[:6], -m[6:]]
A = np.zeros((12, 36)); cst = np.zeros(36)
for i, j in itertools.product(range(6), range(6)): A[i, 6*i + j] = 1; A[6 + j, 6*i + j] = 1; cst[6*i + j] = d[i, 6 + j]
prim = linprog(cst, A_eq=A, b_eq=m, bounds=(0, None)).fun
G = np.array([np.eye(12)[i] - np.eye(12)[j] for i in range(12) for j in range(12) if i != j]); g = np.array([d[i, j] for i in range(12) for j in range(12) if i != j])
dual = -linprog(-sg, A_ub=G, b_ub=g, bounds=(None, None)).fun
check("P7 the most a lift with slope at most 1 can couple to the pattern is W1", abs(prim - dual) < 1e-8, f"{prim:.6f} = {dual:.6f}")

# P8: closed cubic lattice L^3, a charge and its opposite k steps apart; and three pairs at once
L = 9; idx = lambda p: ((p[0] % L)*L + p[1] % L)*L + p[2] % L; sites = list(itertools.product(range(L), repeat=3)); inc = np.zeros((L**3, 3*L**3)); 
for s_, p in enumerate(sites):
    for mu in range(3): t = list(p); t[mu] += 1; inc[idx(p), 3*idx(p) + mu] += 1; inc[idx(t), 3*idx(p) + mu] -= 1
Lap = np.linalg.pinv(inc@inc.T); coul, string = [], []
for k in (1, 2, 3, 4):
    r = np.zeros(L**3); r[idx((0, 0, 0))], r[idx((k, 0, 0))] = 1, -1; coul.append(r@Lap@r/2)
    string.append(linprog(np.ones(6*L**3), A_eq=np.hstack([inc, -inc]), b_eq=r, bounds=(0, None), method='highs').fun)
per = lambda p, q_: sum(min((x - y) % L, (y - x) % L) for x, y in zip(p, q_)); pl, mi = [(0, 0, 0), (4, 1, 2), (7, 7, 3)], [(2, 3, 0), (5, 8, 8), (1, 6, 5)]
r = np.zeros(L**3); [r.__setitem__(idx(p), 1) for p in pl]; [r.__setitem__(idx(p), -1) for p in mi]; C = np.array([[per(p, q_) for q_ in mi] for p in pl]); i, j = linear_sum_assignment(C)
multi = linprog(np.ones(6*L**3), A_eq=np.hstack([inc, -inc]), b_eq=r, bounds=(0, None), method='highs').fun
check("P8a cost = length: the energy is the distance, k = 1..4, and the cheapest pairing for three pairs", np.allclose(string, [1, 2, 3, 4]) and abs(multi - C[i, j].sum()) < 1e-7, f"{np.round(string, 6)}, {multi:.6f} = {C[i, j].sum()}")
check("P8b cost = square: the energy levels off, as Coulomb's does", np.all(np.diff(coul) > 0) and np.diff(coul)[-1] < .1*np.diff(coul)[0] + .02 and coul[3]/coul[0] < 1.6, str(np.round(coul, 4)))
# controls
r = np.zeros(L**3); r[0] = 1
check("C1 control: one bare charge on a closed leaf has no field", linprog(np.ones(6*L**3), A_eq=np.hstack([inc, -inc]), b_eq=r, bounds=(0, None), method='highs').status == 2)
def ran(D): M = sp.zeros(D);  [M.__setitem__((i, j), R()) for i in range(D) for j in range(i + 1, D)]; return M - M.T
def scal(F, D): e, T = stress(F, D); Q = T*T; return Q == Q[0, 0]*sp.eye(D)
check("C2 control: the identity holds in three and four dimensions and fails in five", scal(ran(3), 3) and scal(ran(4), 4) and not scal(ran(5), 5))
Av = sp.Matrix([1, -2, 3, 1]); Tm = T.subs(dict(zip(E + B, (1, 2, 0, -1, 3, 1)))) + Av*Av.T - Av.dot(Av)/2*sp.eye(4); Q = Tm*Tm
check("C3 control: a photon with mass breaks it", Q != Q[0, 0]*sp.eye(4))
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
