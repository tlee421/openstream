"""Ports of ``+Inputs/Model.m``, ``Options.m``, ``Geometry.m`` and ``Obstruction.m``."""

from __future__ import annotations

import math

import numpy as np

from .. import input_enums as E
from .input import Input
from .props import GEOMETRY_PROPS, MODEL_PROPS, OBSTRUCTION_PROPS, OPTIONS_PROPS


class Model(Input):
    """Physical model configuration (port of ``Inputs.Model``)."""

    PROPS = MODEL_PROPS
    G = 9.81
    SOLVERDEPENDENTPROPS = {
        "VAPORFRIC": {
            "THREEFIELD": E.VAPORFRIC.WALLIS,
            "FOURFIELD": E.VAPORFRIC.CONSTANT,
            "DEFAULT": E.VAPORFRIC.WALLIS,
            "DEP_FLAG": E.VAPORFRIC.SOLVER_DEPENDENT,
        }
    }

    def __init__(self, filePath="", modelID=""):
        super().__init__(filePath, "ID", modelID)
        if filePath is None or len(str(filePath)) == 0:
            self.ID = "DEFAULT"
            return
        names, vals, remaining = self._parse_entries(id=modelID)
        self._finish(names, vals, remaining, "OpenSTREAM:Model:defaultValueUsedWarning")

    @classmethod
    def writeInputFile(cls, filePathName, ID, *args):  # noqa: D401 - MATLAB signature
        Input.writeInputFile.__func__(cls, filePathName, "a+", "ID", ID, *args)


class Options(Input):
    """Numerical solver options (port of ``Inputs.Options``)."""

    PROPS = OPTIONS_PROPS

    def __init__(self, filePath="", optionsID=""):
        super().__init__(filePath, "ID", optionsID)
        if filePath is None or len(str(filePath)) == 0:
            self.ID = "DEFAULT"
            return
        names, vals, remaining = self._parse_entries(id=optionsID)
        self._finish(names, vals, remaining, "Options:defaultValueUsedWarning")

    @classmethod
    def writeInputFile(cls, filePathName, ID, *args):
        Input.writeInputFile.__func__(cls, filePathName, "a+", "ID", ID, *args)


class Geometry(Input):
    """Channel geometry (port of ``Inputs.Geometry``)."""

    PROPS = GEOMETRY_PROPS

    def __init__(self, filePath="", geometryID=""):
        super().__init__(filePath, "ID", geometryID)
        if filePath is None or len(str(filePath)) == 0:
            self.ID = "DEFAULT"
            return
        names, vals, remaining = self._parse_entries(id=geometryID)
        self._finish(names, vals, remaining, "OpenSTREAM:Geometry:defaultValueUsedWarning")

    @property
    def HDIAM(self):
        return 4 * self.AREA / np.sum(self.PERIM)

    @property
    def ADIAM(self):
        return 2 * math.sqrt(self.AREA / math.pi)

    @property
    def NWALL(self):
        return int(np.size(self.PERIM))

    @property
    def RWALL(self):
        return self.PERIM / np.sum(self.PERIM)

    def NEXCHANGE(self):
        n = self.NWALL
        if n < 2:
            return 0
        if n == 2:
            return 2
        return 2 * n

    def FILMEXCHANGES(self):
        """List of dicts {wallIdx, perimeter, partners} (0-based wall indices)."""
        n = self.NWALL
        out = []
        for w in range(n):
            if n == 1:
                partners = []
            else:
                prev_w = (w - 1) % n
                next_w = (w + 1) % n
                partners = []
                for p in (prev_w, next_w):
                    if p not in partners:
                        partners.append(p)
            out.append({"wallIdx": w, "perimeter": float(self.PERIM[w]), "partners": partners})
        return out

    @classmethod
    def writeInputFile(cls, filePathName, ID, *args):
        Input.writeInputFile.__func__(cls, filePathName, "a+", "ID", ID, *args)


class Obstruction(Input):
    """Wall obstruction definition (port of ``Inputs.Obstruction``)."""

    PROPS = OBSTRUCTION_PROPS

    def __init__(self, filePath="", obstructionID=""):
        super().__init__(filePath, "ID", obstructionID)
        if filePath is None or len(str(filePath)) == 0:
            self.ID = "DEFAULT"
            return
        # NOTE: MATLAB excludes "WDITH" (typo) so WIDTH is still parsed.
        names, vals, remaining = self._parse_entries(
            id=obstructionID, exclude=("LENGTH", "WDITH", "AREA", "PERIM", "NWALL"))
        self._finish(names, vals, remaining, "Model:defaultValueUsedWarning")
        if self.SHAPE == E.OBSSHAPE.CIRCLE:
            self.LENGTH = self.DIAMETER
            self.WIDTH = self.DIAMETER
            self.AREA = 0.25 * math.pi * self.DIAMETER ** 2
            self.PERIM = np.array([math.pi * self.DIAMETER])
            self.NWALL = 1.0
        else:
            raise ValueError("TWOPHASESOLVER:errorObstruction:invalidShape "
                             "Obstruction shape invalid or not yet implemented")

    @property
    def wallIndex(self) -> int:
        """0-based wall index (MATLAB WALL is 1-based)."""
        return int(self.WALL) - 1

    def HDIAM(self):
        return 4 * self.AREA / np.sum(self.PERIM)

    def placeObsOnWall(self, wallLength, wallWidth):
        axialBounds = wallLength * self.RLOCATION[0] + (self.LENGTH / 2) * np.array([-1.0, 1.0])
        axialBounds[axialBounds < 0] = 0
        spanBounds = wallWidth * self.RLOCATION[1] + (self.WIDTH / 2) * np.array([-1.0, 1.0])
        return axialBounds, spanBounds

    @classmethod
    def writeInputFile(cls, filePathName, ID, *args):
        Input.writeInputFile.__func__(cls, filePathName, "a+", "ID", ID, *args)
