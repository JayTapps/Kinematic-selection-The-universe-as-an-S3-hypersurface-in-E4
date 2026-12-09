"""Is the second root intrinsic, or an artefact of holding mu = (c')^2 fixed?
Vary the mu convention; s=1 must stay a root (it is the exact canal surface only
when mu matches), s2 moves iff it is convention-dependent."""
import sympy as sp
from sympy import Rational as R
import t107f as T
r = sp.Symbol('r')
Af, Ff = 1 + r**2/4, r - r**3/12
r0 = R(1,2)

import bijet as B
orig = T.residual
def residual_mu(Af, Ff, r0, sval, muscale):
    """same as T.residual but with mu multiplied by muscale"""
    src = orig.__code__
    # simplest: monkeypatch by re-implementing the one line via a wrapper
    return None

# re-run with a patched copy of the module-level function
import re
src = open('t107f.py').read()
src = src.replace("    mu = cpr**2\n", "    mu = MUSCALE*cpr**2\n")
src = src.replace("import bijet as B\n", "import bijet as B\nMUSCALE = 1\n",1)
src = src.split('bases = {')[0]
ns = {}
exec(compile(src, 'patched', 'exec'), ns)

print(f"{'mu scale':>10s} {'f(0)':>22s} {'f(1)':>10s} {'s2':>18s}")
for ms in [R(1), R(2), R(1,2), R(0)]:
    ns['MUSCALE'] = ms
    f0 = ns['residual'](Af, Ff, r0, R(0))
    f1 = ns['residual'](Af, Ff, r0, R(1))
    f2 = ns['residual'](Af, Ff, r0, R(2))
    s2 = sp.nsimplify(sp.simplify(2*f0/(f0+f2))) if (f0+f2)!=0 else None
    print(f"{str(ms):>10s} {str(sp.nsimplify(f0))[:22]:>22s} {str(f1):>10s} {str(s2)[:18]:>18s}")
