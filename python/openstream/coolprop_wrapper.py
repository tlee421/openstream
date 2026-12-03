"""Port of the ``+CoolPropWrapper/CoolPropWrapper.m`` MATLAB class.

The MATLAB wrapper calls CoolProp's Python ``AbstractState`` interface, so this
port reproduces the exact same calls (same backend, same phase imposition,
same order of operations), which keeps results bitwise identical as long as
the same CoolProp version is used.
"""

from __future__ import annotations

import numpy as np
import CoolProp
import CoolProp.CoolProp as CP


class CoolPropWrapper:
    EOS = {"HEOS": "HEOS", "TTSE_HEOS": "TTSE&HEOS", "BICUBIC_HEOS": "BICUBIC&HEOS"}

    def __init__(self, fluidName: str = "R245fa"):
        self.fluid = fluidName
        self.AbstractStateSrc = "TTSE&HEOS"
        self.outputMode = "mat"
        self.inputPairType = None
        self.as_phase = ""
        self.CoolProp = None
        self.setFluid(self.fluid)
        self.params = [p for p in CP.get_global_param_string("parameter_list").split(",")]

    # --- configuration ----------------------------------------------------
    def setAbstractStateSrc(self, src: str):
        src = src.upper()
        if src in ("HEOS", "TTSE&HEOS", "BICUBIC&HEOS"):
            self.AbstractStateSrc = src
            self.setFluid(self.fluid)
        elif src in ("DEFAULT", "RESET"):
            self.AbstractStateSrc = "TTSE&HEOS"
            self.setFluid(self.fluid)
        else:
            raise ValueError(f"{src} is not a valid Abstract State source")

    def setFluid(self, fluidName: str):
        self.fluid = fluidName
        self.CoolProp = CP.AbstractState(self.AbstractStateSrc, self.fluid)

    def setOutputMode(self, outputMode: str):
        m = outputMode.lower()
        if m not in ("mat", "vec"):
            raise ValueError("Invalid output mode. [mat|vec]")
        self.outputMode = m

    def setPhase(self, phase):
        self.setSpecifyPhase(phase)

    def setSpecifyPhase(self, phase: str = ""):
        phase = (phase or "").strip().lower()
        self.as_phase = phase
        if phase == "liquid":
            p = CoolProp.iphase_liquid
        elif phase == "gas":
            p = CoolProp.iphase_gas
        elif phase == "twophase":
            p = CoolProp.iphase_twophase
        else:
            p = CoolProp.iphase_not_imposed
        self.CoolProp.specify_phase(p)

    # --- properties -------------------------------------------------------
    def temperature(self, A, a, B, b):
        return self._property(A, a, B, b, ["t"])

    def pressure(self, A, a, B, b):
        return self._property(A, a, B, b, ["p"])

    def enthalpy(self, A, a, B, b):
        return self._property(A, a, B, b, ["h"])

    def entropy(self, A, a, B, b):
        return self._property(A, a, B, b, ["s"])

    def density(self, A, a, B, b):
        return self._property(A, a, B, b, ["rho"])

    def conductivity(self, A, a, B, b):
        return self._property(A, a, B, b, ["k"])

    def viscosity(self, A, a, B, b):
        return self._property(A, a, B, b, ["mu"])

    def cp(self, A, a, B, b):
        return self._property(A, a, B, b, ["cp"])

    def cv(self, A, a, B, b):
        return self._property(A, a, B, b, ["cv"])

    def prandtl(self, A, a, B, b):
        return self._property(A, a, B, b, ["pr"])

    def surfaceTension(self, A, a, B, b):
        curr = self.AbstractStateSrc
        if curr in (self.EOS["BICUBIC_HEOS"], self.EOS["TTSE_HEOS"]):
            self.setAbstractStateSrc(self.EOS["HEOS"])
        g = self._property(A, a, B, b, ["gamma"])
        self.setAbstractStateSrc(curr)
        return g

    def phase(self, A, a, B, b):
        return self._property(A, a, B, b, ["ph"])

    def quality(self, A, a, B, b):
        return self._property(A, a, B, b, ["q"])

    def TsatP(self, P):
        P = np.atleast_1d(np.asarray(P, dtype=float))
        return self._property("p", P, "q", np.zeros(P.size), ["t"])

    def PsatT(self, T):
        T = np.atleast_1d(np.asarray(T, dtype=float))
        return self._property("t", T, "q", np.zeros(T.size), ["p"])

    # --- internals --------------------------------------------------------
    def _retrieve(self, props):
        AS = self.CoolProp
        out = []
        for name in props:
            n = name.lower()
            if n == "p":
                v = AS.p()
            elif n == "t":
                v = AS.T()
            elif n == "h":
                v = AS.hmass()
            elif n == "s":
                v = AS.smass()
            elif n == "k":
                v = AS.conductivity()
            elif n == "mu":
                v = AS.viscosity()
            elif n == "rho":
                v = AS.rhomass()
            elif n == "pr":
                v = AS.Prandtl()
            elif n == "cp":
                v = AS.cpmass()
            elif n == "cv":
                v = AS.cvmass()
            elif n == "gamma":
                v = AS.surface_tension()
            elif n == "rhomolar":
                v = AS.rhomolar()
            elif n == "q":
                v = AS.Q()
            elif n == "ph":
                v = AS.phase()
            else:
                v = np.nan
            out.append(v)
        return out

    def _property(self, Alabel, A, Blabel, B, props):
        A, B, swapped = self._generate_update_pair(Alabel, A, Blabel, B)
        # MATLAB numel()/linear indexing is column-major
        A = np.asarray(A, dtype=float).ravel(order="F")
        B = np.asarray(B, dtype=float).ravel(order="F")
        n, m = A.size, B.size
        pair = self.inputPairType
        AS = self.CoolProp
        if self.outputMode == "mat":
            vals = np.zeros((n, m, len(props)))
            for i in range(n):
                for j in range(m):
                    AS.update(pair, A[i], B[j])
                    vals[i, j, :] = self._retrieve(props)
            if swapped:
                vals = np.transpose(vals, (1, 0, 2))
            if len(props) == 1:
                return vals[:, :, 0]
            return vals
        # vector mode
        if n != m:
            if n == 1:
                n = m
                A = A * np.ones(n)
            elif m == 1:
                m = n
                B = B * np.ones(m)
            else:
                raise ValueError("Vector size mismatch")
        vals = np.zeros((n, len(props)))
        if len(props) == 1:
            p0 = props[0].lower()
            getter = {
                "p": AS.p, "t": AS.T, "h": AS.hmass, "s": AS.smass, "k": AS.conductivity,
                "mu": AS.viscosity, "rho": AS.rhomass, "pr": AS.Prandtl, "cp": AS.cpmass,
                "cv": AS.cvmass, "gamma": AS.surface_tension, "rhomolar": AS.rhomolar,
                "q": AS.Q, "ph": AS.phase,
            }.get(p0)
            for i in range(n):
                AS.update(pair, A[i], B[i])
                vals[i, 0] = getter() if getter is not None else np.nan
        else:
            for i in range(n):
                AS.update(pair, A[i], B[i])
                vals[i, :] = self._retrieve(props)
        return vals

    def _generate_update_pair(self, Alabel, A, Blabel, B):
        a = (Alabel or "").strip().lower()
        b = (Blabel or "").strip().lower()
        pairs = [
            ("q", "t", CoolProp.QT_INPUTS),
            ("p", "q", CoolProp.PQ_INPUTS),
            ("p", "t", CoolProp.PT_INPUTS),
            ("d", "t", CoolProp.DmassT_INPUTS),
            ("h", "t", CoolProp.HmassT_INPUTS),
            ("s", "t", CoolProp.SmassT_INPUTS),
            ("t", "u", CoolProp.TUmass_INPUTS),
            ("d", "h", CoolProp.DmassHmass_INPUTS),
            ("d", "s", CoolProp.DmassSmass_INPUTS),
            ("d", "u", CoolProp.DmassUmass_INPUTS),
            ("d", "p", CoolProp.DmassP_INPUTS),
            ("d", "q", CoolProp.DmassQ_INPUTS),
            ("h", "p", CoolProp.HmassP_INPUTS),
            ("p", "s", CoolProp.PSmass_INPUTS),
            ("p", "u", CoolProp.PUmass_INPUTS),
            ("h", "s", CoolProp.HmassSmass_INPUTS),
            ("s", "u", CoolProp.SmassUmass_INPUTS),
        ]
        for ka, kb, code in pairs:
            if a == ka and b == kb:
                self.inputPairType = code
                return A, B, False
            if a == kb and b == ka:
                self.inputPairType = code
                return B, A, True
        self.inputPairType = CoolProp.INPUT_PAIR_INVALID
        return A, B, False

    # MATLAB property-style accessors used by FluidProperties
    def p_critical(self):
        return self.CoolProp.p_critical()

    def Tmin(self):
        return self.CoolProp.Tmin()

    def Tmax(self):
        return self.CoolProp.Tmax()

    def __getstate__(self):
        d = self.__dict__.copy()
        d["CoolProp"] = None
        return d

    def __setstate__(self, d):
        self.__dict__.update(d)
        self.setFluid(self.fluid)
        self.setPhase(self.as_phase)
