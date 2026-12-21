"""One call, every readout: report(hypersurface_or_metric, ...)."""
import numpy as np
import sympy as sp

from .hypersurface import Hypersurface
from .metric import Metric
from .realize import Realizability
from .integral import integrals
from .classify import classify
from . import physics as _phys


def _sample_points(domain, k=5, seed=1):
    rng = np.random.default_rng(seed)
    lo = np.array([float(a) for a, _ in domain])
    hi = np.array([float(b) for _, b in domain])
    pad = 0.1 * (hi - lo)
    return lo + pad + rng.random((k, len(domain))) * (hi - lo - 2 * pad)


def report(obj, points=None, domain=None, closed=None, physics=False, Lambda=None, a=None, c=0, intrinsic=False):
    """Readouts for a Hypersurface (extrinsic) or a Metric (intrinsic, n = 3).

    points: sample points for pointwise checks; domain: coordinate box for integrals;
    closed: integrate over the domain (default: True when the hypersurface carries a domain).
    physics=True adds the KS leaf reading (needs Lambda, the cutoff)."""
    out = {}
    if isinstance(obj, Hypersurface):
        hs = obj
        domain = domain or getattr(hs, "domain", None)
        if points is None:
            if domain is None:
                raise ValueError("give sample points or a domain")
            points = _sample_points(domain)
        pts = np.asarray(points, float)
        out["object"] = hs.name
        out["principal curvatures at samples"] = hs.principal_curvatures(*[pts[:, i] for i in range(hs.n)])
        out["classification"] = classify(hs, pts)
        if intrinsic and hs.n == 3:
            R = Realizability(hs.metric(), c=c)
            out["intrinsic check (its own metric through the Gauss inversion)"] = R.at(*pts[0])
        if closed is None:
            closed = domain is not None
        if closed:
            out["integral geometry"] = integrals(hs, domain=domain)
            if physics:
                if Lambda is None:
                    raise ValueError("physics=True needs Lambda")
                out["KS leaf reading"] = _phys.ladder(out["integral geometry"]["M_k = ∫σ_k dA"], Lambda, a=a)
                out["KS constants"] = _phys.constants(Lambda)
        return out
    if isinstance(obj, Metric):
        m = obj
        if points is None:
            raise ValueError("give sample points for a metric")
        out["scalar curvature"] = m.scalar
        out["Einstein tensor (mixed)"] = m.mixed(m.einstein)
        if m.n == 3:
            out["conformally flat (Cotton = 0)"] = m.is_conformally_flat()
            R = Realizability(m, c=c)
            out["det M"] = R.detM
            v, res = R.verdict(points)
            out["realizability verdict"] = v
            out["pointwise"] = res
        out["heat-kernel coefficients"] = {k: v for k, v in m.heat_kernel.items() if k in ("a0", "a1", "a2")}
        return out
    raise TypeError("report() takes a Hypersurface or a Metric")


def print_report(rep, indent=0):
    pad = " " * indent
    for k, v in rep.items():
        if isinstance(v, dict):
            print(f"{pad}{k}:")
            print_report(v, indent + 2)
        elif isinstance(v, list) and v and isinstance(v[0], dict):
            print(f"{pad}{k}:")
            for i, item in enumerate(v):
                print(f"{pad}  [{i}]")
                print_report(item, indent + 4)
        else:
            if isinstance(v, np.ndarray):
                v = np.array2string(v, precision=6, suppress_small=True)
            elif isinstance(v, (list, tuple)) and v and isinstance(v[0], (float, np.floating)):
                v = "[" + ", ".join(f"{t:.6g}" for t in v) + "]"
            elif isinstance(v, float):
                v = f"{v:.6g}"
            print(f"{pad}{k}: {v}")
