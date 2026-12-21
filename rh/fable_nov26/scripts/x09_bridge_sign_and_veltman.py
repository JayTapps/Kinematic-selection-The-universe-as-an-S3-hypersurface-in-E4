"""x09 -- two items from the list in NOTES 5.4, done together.

A. [E4] The bridge's fluid equations are Madelung's with the Fisher term's sign reversed.
   Take a forward heat solution fh (d_s fh = D fh'') and a backward one f (d_s f = -D f''), rho = f*fh,
   S = D ln(f/fh), v = dS/dx. Registered before the run:
     A1. continuity:        d_s rho + d_x(rho v) = 0
     A2. Hamilton-Jacobi:   d_s S + v^2/2 + Q_E = 0  with  Q_E = +2 D^2 (sqrt rho)''/sqrt rho.
   Bohm's potential for hbar/2m = D, m = 1 is Q = -2 D^2 (sqrt rho)''/sqrt rho: the opposite sign.
   Checked on a pinned pair (two heat kernels, one from each end) and on a kernel times a plane wave.

B. [OS] A measurement, not a test: the Standard Model's quadratic-cutoff combination for the Higgs mass
   (Veltman's), 6 lambda + (9/4) g2^2 + (3/4) g'^2 - 6 y_t^2, at the Planck scale and at the wall, and the
   scale where it vanishes. Uses x07's validated two-loop run. One-loop combination only.
"""
import importlib.util
import math
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# ------------------------------------------------------------------ A
x, s = sp.symbols('x s', real=True)
D, T, k = sp.symbols('D T k', positive=True)
fh = sp.exp(-x**2/(4*D*(s + 1)))/sp.sqrt(s + 1)                 # forward heat solution
cases = {"pinned pair": sp.exp(-x**2/(4*D*(T - s)))/sp.sqrt(T - s),      # backward heat solutions
         "kernel x plane wave": sp.exp(k*x - D*k**2*s)}
gate("A  fh solves the forward heat equation", sp.simplify(sp.diff(fh, s) - D*sp.diff(fh, x, 2)) == 0)
for name, f in cases.items():
    gate(f"A  f solves the backward heat equation ({name})", sp.simplify(sp.diff(f, s) + D*sp.diff(f, x, 2)) == 0)
    rho = f*fh
    S = D*sp.log(f/fh)
    v = sp.diff(S, x)
    gate(f"A1 continuity ({name})", sp.simplify(sp.diff(rho, s) + sp.diff(rho*v, x)) == 0)
    sq = sp.sqrt(rho)
    QE = 2*D**2*sp.diff(sq, x, 2)/sq
    gate(f"A2 Hamilton-Jacobi with Q_E = +2D^2 (sqrt rho)''/sqrt rho ({name})",
         sp.simplify(sp.diff(S, s) + v**2/2 + QE) == 0)
    gate(f"A2 control: Bohm's sign fails ({name})", sp.simplify(sp.diff(S, s) + v**2/2 - QE) != 0)

# ------------------------------------------------------------------ B
spec = importlib.util.spec_from_file_location("x07", __file__.replace("x09_bridge_sign_and_veltman", "x07_higgs_quartic_at_the_wall"))
import io, contextlib
x07 = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(x07)


def veltman(y, off):
    g1, g2, g3, yt, lam = y
    return 6*(lam + off) + 9/4*g2**2 + 3/4*0.6*g1**2 - 6*yt**2


Mt, Mh, a3 = 172.57, 125.20, 0.1180
y, tr = x07.run(x07.start(Mt, Mh, a3), Mt, 1e30, steps=8000, track=True)
near = lambda mu0: min(tr, key=lambda p: abs(math.log(p[0]/mu0)))[1]
print(f"      Veltman combination at M_t   : {veltman(x07.start(Mt, Mh, a3), 0):+.3f}")
print(f"      at M_Pl                      : {veltman(near(x07.MPL), x07.offset):+.3f}")
print(f"      at the wall (5.3e19 GeV)     : {veltman(near(x07.WALL), x07.offset):+.3f}")
cross = next((mu for mu, yy in tr if veltman(yy, x07.offset) > 0), float('nan'))
print(f"      it vanishes at mu = {cross:.1e} GeV  ({cross/x07.WALL:.1f} times the wall)")
c = veltman(near(x07.WALL), x07.offset)/(16*math.pi**2)
print(f"      so the cutoff term in the Higgs mass^2 at the wall is about {c:+.4f} * Lambda^2 (times an O(1) shape factor)")

print("\nALL PASS" if ok else "\nSOME FAIL")
