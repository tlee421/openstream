"""OpenSTREAM: Open Solvers for Two-phase flow Research, Engineering Analysis and Modeling.

Python port of the MATLAB OpenSTREAM code base.
"""

import numpy as _np

# MATLAB silently produces Inf/NaN on division by zero; mirror that behaviour.
_np.seterr(all="ignore")

from . import input_enums  # noqa: E402,F401
from .inputs import BoundaryConditions, FluidProperties, Geometry, InputSet, Model, Obstruction, Options  # noqa: E402,F401
from .session import LogMode, Session  # noqa: E402,F401

__version__ = "0.1.0"
