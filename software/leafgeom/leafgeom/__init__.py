"""leafgeom: hypersurfaces of Euclidean four-space, intrinsically and extrinsically.

    from leafgeom import Hypersurface, Metric, realizability, integrals, classify, report
"""
from .metric import Metric
from .hypersurface import Hypersurface
from .realize import Realizability, realizability, milnor
from .integral import integrals, sphere_volume
from .classify import classify
from .report import report, print_report
from . import examples, physics

__version__ = "0.1.0"
__all__ = ["Metric", "Hypersurface", "Realizability", "realizability", "milnor", "integrals",
           "sphere_volume", "classify", "report", "print_report", "examples", "physics"]
