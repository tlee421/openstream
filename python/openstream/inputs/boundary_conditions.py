"""Port of ``+Inputs/BoundaryConditions.m``.

In MATLAB the constructor returns an object *array* (one element per time
entry of the input file).  In Python :meth:`BoundaryConditions.read` returns a
list of :class:`BoundaryConditions`; ``BoundaryConditions()`` creates a single
naive (default) object.
"""

from __future__ import annotations

import warnings

import numpy as np

from .input import Input, _is_empty_value, convert_value, default_value
from .model import Geometry
from .props import BOUNDARYCONDITIONS_PROPS


class BoundaryConditions(Input):
    PROPS = BOUNDARYCONDITIONS_PROPS

    def __init__(self, filePath="", geometryObjInput=None):
        super().__init__("")
        self.TIME = np.zeros(0)
        self.WPOWER = np.ones((1, 1))
        self.geometryObj = geometryObjInput if geometryObjInput is not None else Geometry()
        if filePath:
            raise TypeError("Use BoundaryConditions.read(filePath, geometry) to read a file")

    # --- reading --------------------------------------------------------
    @classmethod
    def read(cls, filePath, geometryObjInput=None):
        geom = geometryObjInput if geometryObjInput is not None else Geometry()
        reader = cls.__new__(cls)
        Input.__init__(reader, filePath)  # parse all entries (no key filtering)
        entries = reader._inputStruct
        objs = [cls("", geom) for _ in entries]

        defaultNames, defaultVals = [], []
        remaining = list(reader._entry_fields())
        for prop in reader.listInputProperties():
            isSpecified, useDefault, defaultValue = reader.validateInputEntry(prop)
            if not useDefault:
                for o, e in zip(objs, entries):
                    raw = e.get(prop.name, np.zeros(0))
                    if _is_empty_value(raw):
                        # MATLAB deal([]) into a validated property
                        if prop.size in ("scalarOrEmpty",):
                            val = np.zeros(0)
                        else:
                            raise ValueError(f"Invalid empty value for {prop.name}")
                    else:
                        val = convert_value(prop, raw)
                    object.__setattr__(o, prop.name, val)
            else:
                defaultNames.append(prop.name)
                defaultVals.append(defaultValue)
            if isSpecified and prop.name in remaining:
                remaining.remove(prop.name)

        if remaining:
            warnings.warn(f"INPUTS.BOUNDARYCONDITIONS: These entries were not used: \n\t {' '.join(remaining)} ")
            for o, e in zip(objs, entries):
                o.extra = {k: e.get(k) for k in remaining}
        if defaultNames:
            reader.warnings.append({"warnID": "OpenSTREAM:BoundaryConditions:defaultValueUsedWarning",
                                    "msg": reader.defaultValueUsedReport(defaultNames, defaultVals)})

        # WMESH consistency
        for o in objs:
            s = float(np.sum(o.WMESH))
            if abs(s - geom.LENGTH) > 1e-3 * max(abs(s), abs(geom.LENGTH)):
                raise ValueError("OpenSTREAM:InputError:BoundaryCondtionsInconsistency Inconsistent WMESH lengths.")
        # WPOWER consistency
        for i, o in enumerate(objs):
            wp = np.asarray(o.WPOWER, dtype=float)
            if wp.ndim < 2:
                wp = wp.reshape(-1, 1)
            nmesh = np.size(o.WMESH)
            if wp.shape[0] != nmesh * geom.NWALL:
                raise ValueError("OpenSTREAM:InputError:BoundaryCondtionsInconsistency Inconsistent WPOWER array size.")
        for i, o in enumerate(objs):
            wp = np.asarray(o.WPOWER, dtype=float)
            if wp.ndim < 2:
                wp = wp.reshape(-1, 1)
            wp = wp.reshape(np.size(o.WMESH), -1, order="F")
            if np.all(wp == 0):
                wp = wp * 0 + 1
                warnings.warn(f"All elements of WPOWER at time index {i+1} is 0. Using 1 instead.")
            o.WPOWER = wp
        # keep the reader's warnings on the first object (InputSet reports them)
        if objs:
            objs[0].warnings = reader.warnings
        return objs

    # --- saturation helpers ----------------------------------------------
    def TSAT(self, fluidObj):
        return fluidObj.coolpropH.TsatP(self.PRESSURE)

    def HF(self, fluidObj):
        return fluidObj.coolpropH.enthalpy("P", self.PRESSURE, "Q", 0)

    def HG(self, fluidObj):
        return fluidObj.coolpropH.enthalpy("P", self.PRESSURE, "Q", 1)

    def TIN(self, fluidObj):
        return fluidObj.coolpropH.temperature("P", self.PRESSURE, "H", self.HIN)

    def DTIN(self, fluidObj):
        return self.TSAT(fluidObj) - self.TIN(fluidObj)

    def DHIN(self, fluidObj):
        return self.HF(fluidObj) - self.HIN

    def XIN(self, fluidObj):
        return -self.DHIN(fluidObj) / (self.HG(fluidObj) - self.HF(fluidObj))

    @staticmethod
    def writeInputFile(filePathName, TIME, PRESSURE, HIN, MFLOW, *args):
        mode = "w+" if TIME == 0 else "a+"
        Input.writeInputFile.__func__(BoundaryConditions, filePathName, mode,
                                      "TIME", TIME, "PRESSURE", PRESSURE, "HIN", HIN, "MFLOW", MFLOW, *args)
