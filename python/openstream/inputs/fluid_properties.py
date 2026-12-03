"""Port of ``+Inputs/FluidProperties.m``."""

from __future__ import annotations

import numpy as np

from .. import input_enums as E
from ..coolprop_wrapper import CoolPropWrapper
from ..mlab import fminbnd
import CoolProp.CoolProp as CP


class FluidProperties:
    """Saturated / system-pressure fluid properties.

    ``FluidProperties.create(P, model)`` returns a list with one object per
    pressure in ``P`` (MATLAB returns an object array).  All objects share the
    same CoolProp wrapper handle.
    """

    def __init__(self):
        self.FLUID = "WATER"
        self.PROPERTIES = E.FLUIDPROPERTIES.SATURATED
        for k in ("PRESSURE", "TSAT", "RHOF", "RHOG", "MUF", "MUG", "HF", "HG", "SIGMA", "KF", "KG",
                  "CPF", "CPG", "ALPHAF", "ALPHAG", "PRANDTLF", "PRANDTLG", "PCRIT", "PTRIPLE", "UC", "QK",
                  "TMIN", "HMIN", "TMAX", "HMAX", "QKMAX"):
            setattr(self, k, 1.0)
        self.HFG = 0.0
        self.coolpropH = None

    @classmethod
    def create(cls, P, modelObj):
        P = np.atleast_1d(np.asarray(P, dtype=float)).ravel()
        cp = CoolPropWrapper(modelObj.FLUID)
        cp.setAbstractStateSrc(cp.EOS["BICUBIC_HEOS"])
        cp.setOutputMode("vec")

        cp.setSpecifyPhase("twophase")
        TSAT = cp.temperature("P", P, "Q", 1)
        RHOF = cp.density("P", P, "Q", 0)
        RHOG = cp.density("P", P, "Q", 1)
        MUF = cp.viscosity("P", P, "Q", 0)
        MUG = cp.viscosity("P", P, "Q", 1)
        HF = cp.enthalpy("P", P, "Q", 0)
        HG = cp.enthalpy("P", P, "Q", 1)
        SIGMA = cp.surfaceTension("P", P, "Q", 1)
        KF = cp.conductivity("P", P, "Q", 0)
        KG = cp.conductivity("P", P, "Q", 1)
        CPF = cp.cp("P", P, "Q", 0)
        CPG = cp.cp("P", P, "Q", 1)
        ALPHAF = KF / RHOF / CPF
        ALPHAG = KG / RHOG / CPG
        PRANDTLF = cp.prandtl("P", P, "Q", 0)
        PRANDTLG = cp.prandtl("P", P, "Q", 1)
        cp.setSpecifyPhase("")

        PCRIT = cp.CoolProp.p_critical()
        PTRIPLE = CP.PropsSI("ptriple", cp.fluid)
        G = modelObj.G
        UC = (SIGMA * G * (RHOF - RHOG) / RHOG ** 2) ** 0.25
        QK = RHOG * (HG - HF) * UC

        TMIN = cp.CoolProp.Tmin() + 1
        HMIN = cp.enthalpy("P", P, "T", TMIN)
        TMAX = cp.CoolProp.Tmax() - 1
        HMAX = cp.enthalpy("P", P, "T", TMAX)

        def QKF(p):
            rg = cp.density("P", p, "Q", 1)
            hg = cp.enthalpy("P", p, "Q", 1)
            hf = cp.enthalpy("P", p, "Q", 0)
            sg = cp.surfaceTension("P", p, "Q", 1)
            rf = cp.density("P", p, "Q", 0)
            rg2 = cp.density("P", p, "Q", 1)
            return float((rg * (hg - hf) * (sg * G * (rf - rg2) / cp.density("P", p, "Q", 1) ** 2) ** 0.25).ravel()[0])

        _, qneg = fminbnd(lambda p: -QKF(p), PTRIPLE, PCRIT)
        QKMAX = -qneg

        objs = []
        for i in range(P.size):
            o = cls()
            o.FLUID = modelObj.FLUID
            o.PROPERTIES = modelObj.PROPERTIES
            o.coolpropH = cp
            o.PRESSURE = float(P[i])
            o.TSAT = float(TSAT[i, 0])
            o.RHOF = float(RHOF[i, 0])
            o.RHOG = float(RHOG[i, 0])
            o.MUF = float(MUF[i, 0])
            o.MUG = float(MUG[i, 0])
            o.HF = float(HF[i, 0])
            o.HG = float(HG[i, 0])
            o.HFG = float(HG[i, 0] - HF[i, 0])
            o.SIGMA = float(SIGMA[i, 0])
            o.KF = float(KF[i, 0])
            o.KG = float(KG[i, 0])
            o.CPF = float(CPF[i, 0])
            o.CPG = float(CPG[i, 0])
            o.ALPHAF = float(ALPHAF[i, 0])
            o.ALPHAG = float(ALPHAG[i, 0])
            o.PRANDTLF = float(PRANDTLF[i, 0])
            o.PRANDTLG = float(PRANDTLG[i, 0])
            o.PCRIT = float(PCRIT)
            o.PTRIPLE = float(PTRIPLE)
            o.UC = float(UC[i, 0])
            o.QK = float(QK[i, 0])
            o.TMIN = float(TMIN)
            o.HMIN = float(HMIN[i, 0])
            o.TMAX = float(TMAX)
            o.HMAX = float(HMAX[i, 0])
            o.QKMAX = float(QKMAX)
            objs.append(o)
        return objs

    # --- generic properties (shape-preserving helpers) --------------------
    @staticmethod
    def _n(H):
        return int(np.size(H))

    def _col(self, vals, H):
        """CoolProp vec output is (numel,1) — matches MATLAB."""
        return vals

    def T(self, H):
        H = np.fmin(np.fmax(np.asarray(H, dtype=float), self.HMIN), self.HMAX)
        return self.coolpropH.temperature("P", self.PRESSURE, "H", H)

    def H(self, T):
        return self.coolpropH.enthalpy("P", self.PRESSURE, "T", T)

    def _sat_or(self, sat_value, H, liquid, getter):
        if self.PROPERTIES == E.FLUIDPROPERTIES.SATURATED:
            return np.full((self._n(H), 1), sat_value)
        H = np.asarray(H, dtype=float)
        if liquid:
            H = np.fmax(np.fmin(H, self.HF), self.HMIN)
        else:
            H = np.fmin(np.fmax(H, self.HG), self.HMAX)
        return getter("P", self.PRESSURE, "H", H)

    def RHOL(self, H):
        return self._sat_or(self.RHOF, H, True, self.coolpropH.density)

    def RHOV(self, H):
        return self._sat_or(self.RHOG, H, False, self.coolpropH.density)

    def MUL(self, H):
        return self._sat_or(self.MUF, H, True, self.coolpropH.viscosity)

    def MUV(self, H):
        return self._sat_or(self.MUG, H, False, self.coolpropH.viscosity)

    def KL(self, H):
        return self._sat_or(self.KF, H, True, self.coolpropH.conductivity)

    def KV(self, H):
        return self._sat_or(self.KG, H, False, self.coolpropH.conductivity)

    def CPL(self, H):
        return self._sat_or(self.CPF, H, True, self.coolpropH.cp)

    def CPV(self, H):
        return self._sat_or(self.CPG, H, False, self.coolpropH.cp)

    def ALPHAL(self, H):
        if self.PROPERTIES == E.FLUIDPROPERTIES.SATURATED:
            return np.full((self._n(H), 1), self.ALPHAF)
        return self.KL(H) / self.RHOL(H) / self.CPL(H)

    def ALPHAV(self, H):
        if self.PROPERTIES == E.FLUIDPROPERTIES.SATURATED:
            return np.full((self._n(H), 1), self.ALPHAG)
        return self.KV(H) / self.RHOV(H) / self.CPV(H)

    def PRANDTLL(self, H):
        return self._sat_or(self.PRANDTLF, H, True, self.coolpropH.prandtl)

    def PRANDTLV(self, H):
        return self._sat_or(self.PRANDTLG, H, False, self.coolpropH.prandtl)

    @staticmethod
    def transient(objs, param, tIdx=None):
        if tIdx is None:
            tIdx = range(len(objs))
        return np.array([getattr(objs[i], param) for i in tIdx])
