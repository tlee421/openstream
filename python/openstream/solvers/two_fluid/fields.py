"""Ports of ``+Solvers/+TwoFluid`` Mixture, Liquid, Vapor and REGIMES.

MATLAB quirks reproduced on purpose (marked ``NOTE``):
* ``Vapor.X`` ignores its ``zIdx`` argument (``nargin < 3`` test).
* ``Liquid.REV`` evaluates vapor properties at the *liquid* enthalpy.
* ``FLOWREGIME`` writes masks of size ``len(zIdx)`` into an ``NZ x NWALL``
  array with linear (column-major) indexing.
"""

from __future__ import annotations

import enum
import math

import numpy as np

from ... import input_enums as E
from ...mlab import idx as _idx
from ..base import AbstractField

fmax = np.fmax
fmin = np.fmin


def sum2(a):
    return np.sum(a, axis=1, keepdims=True)


class REGIMES(enum.IntEnum):
    LIQUID = 0
    BUBBLY_SUBCOOLED = 1
    BUBBLY_SATURATED = 2
    INTERMEDIATE = 3
    ANNULAR = 4
    DFFB = 5


def _lin_mask_set(arr, mask, value):
    """MATLAB ``arr(mask) = value`` where mask may be smaller than arr."""
    lin = np.flatnonzero(np.asarray(mask, dtype=bool).reshape(-1, order="F"))
    f = arr.reshape(-1, order="F")
    f[lin] = value
    return f.reshape(arr.shape, order="F")


class TFMixture:
    """Two-fluid mixture (aggregates the liquid and vapor fields)."""

    def __init__(self, mixture, liquid, vapor):
        self.mixture = mixture
        self.liquid = liquid
        self.vapor = vapor
        self.fluid = liquid.fluid
        self.inputSet = liquid.inputSet
        self.NZ = liquid.NZ

    def _z(self, z):
        return _idx(z, self.NZ)

    def TIME(self):
        return self.mixture.TIME

    def Z(self, z=None):
        return np.asarray(self.mixture.Z).reshape(-1, 1)[self._z(z)]

    def HFLUX(self, z=None):
        return self.mixture.HFLUX[self._z(z), :]

    def LHGR(self, z=None):
        z = self._z(z)
        return self.HFLUX(z) * self.inputSet.geometry.PERIM

    def WALEVAPRATIO(self, z=None):
        return self.mixture.WALEVAPRATIO(self._z(z))

    def W(self, z=None):
        z = self._z(z)
        return self.liquid.W[z] + self.vapor.W[z]

    def MFLUX(self, z=None):
        z = self._z(z)
        return self.W(z) / self.inputSet.geometry.AREA

    def RHO(self, z=None):
        z = self._z(z)
        RHOV = self.fluid.RHOV(self.vapor.H[z])
        RHOL = self.fluid.RHOL(self.liquid.H[z])
        VF = self.vapor.VF(self.liquid, z)
        return (1 - VF) * RHOL + VF * RHOV

    def U(self, z=None):
        z = self._z(z)
        RHOV = self.fluid.RHOV(self.vapor.H[z])
        RHOL = self.fluid.RHOL(self.liquid.H[z])
        VF = self.vapor.VF(self.liquid, z)
        return (((1 - VF) * RHOL * self.liquid.U[z] + VF * RHOV * self.vapor.U[z])
                / ((1 - VF) * RHOL + VF * RHOV))

    def TAUW(self, z=None):
        return self.mixture.TAUW(self._z(z))

    def DPDZ(self, z=None):
        z = self._z(z)
        return self.mixture.DP["Tot"][z] / self.mixture.DZ

    def H(self, z=None):
        z = self._z(z)
        return (self.liquid.W[z] * self.liquid.H[z] + self.vapor.W[z] * self.vapor.H[z]) / self.W(z)

    def XEQ(self, z=None):
        return self.mixture.XEQ(self._z(z))

    def VF(self, z=None):
        return self.vapor.VF(self.liquid, self._z(z))

    def OAFX(self, z=None):
        return self.mixture.OAFX(self._z(z))

    def AFDISTR(self, p1, p2, z=None):
        return self.mixture.AFDISTR(p1, p2, self._z(z))

    def CHF(self, z=None):
        return self.mixture.CHF(self._z(z))

    def CBT(self, z=None):
        return self.mixture.CBT(self._z(z))

    def RELAXTCOND(self, z=None):
        return self.mixture.RELAXTCOND(self._z(z))

    def RELAXTEVAP(self, z=None):
        return self.mixture.RELAXTEVAP(self._z(z))


class _TFField(AbstractField):
    flowProperties = ("W", "U", "H", "ITR")

    def __init__(self, inputSet=None, fluid=None):
        self.NZ = 0
        self.NTIME = 0
        self.TIME = 0.0
        self.DT = 0.0
        self.TIDX = 1
        self.Z = np.ones((1, 1))
        self.W = np.ones((1, 1))
        self.U = np.ones((1, 1))
        self.H = np.full((1, 1), 1e6)
        self.ITR = {}
        self.mix = None
        self.DZ = 0.0
        self.inputSet = inputSet
        self.fluid = fluid

    def _z(self, z):
        return _idx(z, self.NZ)

    def T(self, z=None):
        return self.fluid.T(self.H[self._z(z)])


class Liquid(_TFField):

    def X(self, z=None):
        z = self._z(z)
        return self.W[z] / self.mix.W(z)

    def VF(self, vapor, z=None):
        z = self._z(z)
        return 1 - vapor.VF(self, z)

    def J(self, z=None):
        z = self._z(z)
        return self.W[z] / self.fluid.RHOL(self.H[z]) / self.inputSet.geometry.AREA

    def S(self, vapor, z=None):
        z = self._z(z)
        return vapor.U[z] / self.U[z]

    def AREA(self, vapor, z=None):
        z = self._z(z)
        return self.VF(vapor, z) * self.inputSet.geometry.AREA

    def USLIP(self, vapor, z=None):
        z = self._z(z)
        AREA = self.inputSet.geometry.AREA
        RHOL = self.fluid.RHOL(self.H[z])
        RHOV = self.fluid.RHOV(vapor.H[z])
        S = self.inputSet.model.SLIP
        VF = fmax(0, vapor.W[z] / (S * self.W[z] * RHOV / RHOL + vapor.W[z]))
        return self.mix.W(z) / AREA / (RHOL * (1 - VF) + RHOV * VF * S)

    def VR(self, vapor, z=None):
        z = self._z(z)
        m = self.inputSet.model.LOCRELVEL
        if m == "AREAMEAN":
            return vapor.U[z] - self.U[z]
        if m == "SCALED":
            return self.inputSet.model.RELVELCST * (vapor.U[z] - self.U[z])
        if m == "DRIFT":
            vr = vapor.VF(self, z) * (vapor.U[z] - self.U[z])
            vrl = self.VF(vapor, z) * (vapor.U[z] - self.U[z])
            sel = self.VF(vapor, z) < 0.5
            vr[sel] = vrl[sel]
            return vr
        # FLOWREGIME (not a member of LOCRELVEL in MATLAB either)
        raise NotImplementedError("LOCRELVEL FLOWREGIME is not reachable in MATLAB")

    def RE(self, z=None):
        z = self._z(z)
        return 4 * np.abs(self.W[z]) / self.fluid.MUL(self.H[z]) / np.sum(self.inputSet.geometry.PERIM)

    def REV(self, vapor, z=None):
        z = self._z(z)
        # NOTE: MATLAB evaluates RHOV/MUV at the liquid enthalpy
        RHOV = self.fluid.RHOV(self.H[z])
        MUV = self.fluid.MUV(self.H[z])
        return RHOV * np.abs(self.VR(vapor, z)) * self.L(z) / MUV

    def VISC(self, vapor, z=None):
        z = self._z(z)
        RHOV = self.fluid.RHOV(vapor.H[z])
        RHOL = self.fluid.RHOL(self.H[z])
        MUV = self.fluid.MUV(vapor.H[z])
        SIG = self.fluid.SIGMA
        G = self.inputSet.model.G
        return MUV / np.sqrt(RHOV * SIG * np.sqrt(G * SIG / np.abs(RHOL - RHOV)))

    def XTR_SUB(self):
        return self.inputSet.model.WBOILINGXSUB

    def XTR_SAT(self):
        return self.inputSet.model.WBOILINGXSAT

    def XTR_ITM(self):
        return 0.1

    def XTR_ANN(self):
        return float(np.nanmin(self.mix.OAFX()))

    def FLOWREGIME(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        XEQ = np.tile(self.mix.XEQ(z), (1, geom.NWALL))
        CBT = self.mix.CBT(z)
        ids = np.zeros((self.NZ, geom.NWALL))
        ids = _lin_mask_set(ids, XEQ > self.XTR_SUB(), 1)
        ids = _lin_mask_set(ids, XEQ > self.XTR_SAT(), 2)
        ids = _lin_mask_set(ids, XEQ > self.XTR_ITM(), 3)
        ids = _lin_mask_set(ids, XEQ > self.XTR_ANN(), 4)
        ids = _lin_mask_set(ids, CBT, 5)
        return ids.astype(int), ids

    def FLOWID(self, z=None):
        return self.FLOWREGIME(z)[1]

    def L(self, z=None):
        z = self._z(z)
        return np.full((z.size, 1), self.inputSet.model.INTLENGTHLCST)

    def INTAREA(self, vapor, z=None):
        z = self._z(z)
        self.FLOWREGIME(z)  # evaluated (unused) in MATLAB
        aiv = 6 * vapor.VF(self, z) / vapor.L(z)
        ail = 6 * self.VF(vapor, z) / self.L(z)
        return fmax(0, self.mix.AFDISTR(aiv, ail, z))

    def HFLUXWALEVAP(self, z=None):
        z = self._z(z)
        return -self.WALEVAPRATIO(z) * self.mix.HFLUX(z)

    def HFLUX(self, z=None):
        z = self._z(z)
        return self.HWALHEAT(z) / self.inputSet.geometry.PERIM + self.HFLUXWALEVAP(z)

    def MINT(self, vapor, z=None):
        z = self._z(z)
        model = self.inputSet.model
        if model.INTNU in ("CONSTANT", "RANZMARSHALL"):
            ev, co = self.INTHFLUX(vapor, z)
            HL = self.H[z]
            HV = vapor.H[z]
            if model.INTTRANSH == "BULK":
                Mcf = co / (HV - HL)
                Mef = ev / (HV - HL)
            else:
                Mcf = co / (self.fluid.HG - HL)
                Mef = ev / (HV - self.fluid.HF)
            AREA = self.inputSet.geometry.AREA
            Mcond = AREA * self.INTAREA(vapor, z) * Mcf
            Mevap = -AREA * self.INTAREA(vapor, z) * Mef
        else:
            mix = self.mix
            UVeq = vapor.U[z]
            WVeq = mix.W(z) * mix.XEQ(z)
            Wint = -(WVeq - vapor.W[z])
            Mcond = fmax(0, Wint / UVeq / mix.RELAXTCOND(z))
            Mevap = fmin(0, Wint / UVeq / mix.RELAXTEVAP(z))
        Mcond = fmin(Mcond, vapor.W[z] / self.DZ)
        Mevap = -fmin(-Mevap, self.W[z] / self.DZ)
        PERIM = self.inputSet.geometry.PERIM
        return Mcond * PERIM / np.sum(PERIM), Mevap * PERIM / np.sum(PERIM)

    def MINTEVAP(self, vapor, z=None):
        return self.MINT(vapor, z)[1]

    def MINTCOND(self, vapor, z=None):
        return self.MINT(vapor, z)[0]

    def WALEVAPRATIO(self, z=None):
        return self.mix.WALEVAPRATIO(self._z(z))

    def MWALEVAP(self, vapor, z=None):
        z = self._z(z)
        model = self.inputSet.model
        if model.INTTRANSH == "BULK":
            HFG = vapor.H[z] - self.H[z]
        else:
            HFG = self.fluid.HG - self.H[z]
        return self.inputSet.geometry.PERIM * self.HFLUXWALEVAP(z) / HFG

    def MTOT(self, vapor, z=None):
        z = self._z(z)
        Mc, Me = self.MINT(vapor, z)
        return Mc + Me + self.MWALEVAP(vapor, z)

    def INTNU(self, vapor, z=None):
        z = self._z(z)
        model = self.inputSet.model
        if model.INTNU == "CONSTANT":
            return np.full((z.size, 1), model.INTNULCST)
        if model.INTNU == "RANZMARSHALL":
            Re = self.REV(vapor, z)
            Pr = self.fluid.PRANDTLV(self.H[z])
            c = model.RANZMARSHALLLCST
            return c[0] + c[1] * Re ** c[2] * Pr ** c[3]
        return np.full((z.size, 1), np.nan)

    def INTHFLUX(self, vapor, z=None):
        z = self._z(z)
        L = vapor.L(z)
        INTNUV = vapor.INTNU(self, z)
        KL = self.fluid.KL(self.H[z])
        hv = INTNUV * KL / L
        hv[L <= 1e-6] = 0
        L = self.L(z)
        INTNUL = self.INTNU(vapor, z)
        KV = vapor.fluid.KV(vapor.H[z])
        hl = INTNUL * KV / L
        hl[L <= 1e-6] = 0
        h = fmax(0, self.mix.AFDISTR(hv, hl, z))
        TSAT = self.fluid.TSAT
        return fmax(0, h * (vapor.T(z) - TSAT)), fmax(0, h * (TSAT - self.T(z)))

    def HINT(self, vapor, z=None):
        z = self._z(z)
        Mc, Me = self.MINT(vapor, z)
        HL = self.H[z]
        if self.inputSet.model.INTTRANSH == "BULK":
            return Mc * (vapor.H[z] - HL), np.zeros((z.size, self.inputSet.geometry.NWALL))
        return Mc * (self.fluid.HG - HL), Me * (self.fluid.HF - HL)

    def HWALEVAP(self, vapor, z=None):
        z = self._z(z)
        Mw = self.MWALEVAP(vapor, z)
        HL = self.H[z]
        if self.inputSet.model.INTTRANSH == "BULK":
            return Mw * (vapor.H[z] - HL)
        return Mw * (self.fluid.HG - HL)

    def HWALHEAT(self, z=None):
        z = self._z(z)
        return (~self.mix.CBT(z)).astype(float) * self.mix.LHGR(z)

    def HTOT(self, vapor, z=None):
        z = self._z(z)
        Hc, He = self.HINT(vapor, z)
        return Hc + He + self.HWALEVAP(vapor, z) + self.HWALHEAT(z)

    def FGRAV(self, vapor, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        RHOL = self.fluid.RHOL(self.H[z])
        return -(self.inputSet.model.G * math.cos(geom.ANGLE * math.pi / 180) * RHOL) * self.VF(vapor, z) * geom.AREA

    def FBUOY(self, vapor, z=None):
        z = self._z(z)
        return self.inputSet.geometry.AREA * self.VF(vapor, z) * self.mix.DPDZ(z)

    def TAUW(self, z=None):
        return self.mix.TAUW(self._z(z))

    def FWALL(self, vapor, z=None):
        z = self._z(z)
        return -self.VF(vapor, z) * self.TAUW(z) * np.sum(self.inputSet.geometry.PERIM)

    def CD(self, vapor, z=None):
        z = self._z(z)
        Re = np.array(self.REV(vapor, z), copy=True)
        Re[Re <= 1e-3] = 1e-3
        model = self.inputSet.model
        d = model.DROPDRAG
        if d == E.DROPDRAG.CONSTANT:
            cd = np.full((z.size, 1), model.DROPDRAGCOEF)
        elif d == E.DROPDRAG.STOKES:
            cd = 24 / Re
        elif d == E.DROPDRAG.VISCOUS:
            cd = 24 / Re * (1 + 0.15 * Re ** 0.687)
        else:
            mult = math.sqrt(2) / 3 * (1 - self.VF(vapor, z)) ** 2
            cd = self.VISC(vapor, z) * Re * mult
        return fmin(cd, 1)

    def FDRAG(self, vapor, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        AREA = geom.AREA
        RHOV = self.fluid.RHOV(vapor.H[z])
        RHOL = self.fluid.RHOL(self.H[z])
        VR = self.VR(vapor, z)
        INTAREA = self.INTAREA(vapor, z)
        Fv = AREA * INTAREA * 0.5 * vapor.CD(self, z) * RHOL * VR * np.abs(VR)
        Fl = AREA * INTAREA * 0.5 * self.CD(vapor, z) * RHOV * VR * np.abs(VR)
        return self.mix.AFDISTR(Fv, Fl, z)

    def FINTCOND(self, vapor, z=None):
        z = self._z(z)
        return sum2(self.MINTCOND(vapor, z)) * (vapor.U[z] - self.U[z])

    def FTOT(self, vapor, z=None):
        z = self._z(z)
        return (self.FGRAV(vapor, z) + self.FBUOY(vapor, z) + self.FWALL(vapor, z)
                + self.FDRAG(vapor, z) + self.FINTCOND(vapor, z))


class Vapor(_TFField):

    def X(self, z=None):
        # NOTE: MATLAB tests nargin < 3, so zIdx is always reset to all nodes
        z = np.arange(self.NZ)
        return self.W[z] / self.mix.W(z)

    def VF(self, liquid, z=None):
        z = self._z(z)
        RHOL = liquid.fluid.RHOL(liquid.H[z])
        RHOV = liquid.fluid.RHOV(self.H[z])
        return fmax(0, self.W[z] / (liquid.S(self, z) * liquid.W[z] * RHOV / RHOL + self.W[z]))

    def J(self, z=None):
        z = self._z(z)
        return self.W[z] / self.fluid.RHOV(self.H[z]) / self.inputSet.geometry.AREA

    def AREA(self, liquid, z=None):
        z = self._z(z)
        return self.VF(liquid, z) * self.inputSet.geometry.AREA

    def USLIP(self, liquid, z=None):
        z = self._z(z)
        return liquid.USLIP(self, z) * self.inputSet.model.SLIP

    def RE(self, z=None):
        z = self._z(z)
        return 4 * self.W[z] / self.fluid.MUV(self.H[z]) / np.sum(self.inputSet.geometry.PERIM)

    def REL(self, liquid, z=None):
        z = self._z(z)
        RHOL = self.fluid.RHOL(self.H[z])
        MUL = self.fluid.MUL(self.H[z])
        return RHOL * np.abs(liquid.VR(self, z)) * self.L(z) / MUL

    def VISC(self, liquid, z=None):
        z = self._z(z)
        RHOV = self.fluid.RHOV(self.H[z])
        RHOL = self.fluid.RHOL(liquid.H[z])
        MUL = self.fluid.MUL(liquid.H[z])
        SIG = self.fluid.SIGMA
        G = self.inputSet.model.G
        return MUL / np.sqrt(RHOL * SIG * np.sqrt(G * SIG / np.abs(RHOL - RHOV)))

    def FLOWREGIME(self, liquid, z=None):
        return liquid.FLOWREGIME(self._z(z))[0]

    def L(self, z=None):
        z = self._z(z)
        return np.full((z.size, 1), self.inputSet.model.INTLENGTHVCST)

    def INTAREA(self, liquid, z=None):
        return liquid.INTAREA(self, self._z(z))

    def HFLUXWALEVAP(self, liquid, z=None):
        return -liquid.HFLUXWALEVAP(self._z(z))

    def HFLUX(self, z=None):
        z = self._z(z)
        return self.HWALHEAT(z) / self.inputSet.geometry.PERIM

    def MINT(self, liquid, z=None):
        Mc, Me = liquid.MINT(self, self._z(z))
        return -Mc, -Me

    def MINTEVAP(self, liquid, z=None):
        return self.MINT(liquid, z)[1]

    def MINTCOND(self, liquid, z=None):
        return self.MINT(liquid, z)[0]

    def WALEVAPRATIO(self, liquid, z=None):
        return liquid.WALEVAPRATIO(self._z(z))

    def MWALEVAP(self, liquid, z=None):
        return -liquid.MWALEVAP(self, self._z(z))

    def MTOT(self, liquid, z=None):
        return -liquid.MTOT(self, self._z(z))

    def INTNU(self, liquid, z=None):
        z = self._z(z)
        model = self.inputSet.model
        if model.INTNU == "CONSTANT":
            return np.full((z.size, 1), model.INTNUVCST)
        if model.INTNU == "RANZMARSHALL":
            Re = self.REL(liquid, z)
            Pr = self.fluid.PRANDTLL(self.H[z])
            c = model.RANZMARSHALLVCST
            return c[0] + c[1] * Re ** c[2] * Pr ** c[3]
        return np.full((z.size, 1), np.nan)

    def INTHFLUX(self, liquid, z=None):
        return liquid.INTHFLUX(self, self._z(z))

    def HINT(self, liquid, z=None):
        z = self._z(z)
        Mc, Me = self.MINT(liquid, z)
        HV = self.H[z]
        if liquid.inputSet.model.INTTRANSH == "BULK":
            return np.zeros((z.size, self.inputSet.geometry.NWALL)), Me * (liquid.H[z] - HV)
        return Mc * (self.fluid.HG - HV), Me * (self.fluid.HF - HV)

    def HWALEVAP(self, liquid, z=None):
        z = self._z(z)
        if liquid.inputSet.model.INTTRANSH == "BULK":
            return np.zeros((z.size, self.inputSet.geometry.NWALL))
        Mw = self.MWALEVAP(liquid, z)
        return Mw * (self.fluid.HG - self.H[z])

    def HWALHEAT(self, z=None):
        z = self._z(z)
        return self.mix.CBT(z).astype(float) * self.mix.LHGR(z)

    def HTOT(self, liquid, z=None):
        z = self._z(z)
        Hc, He = self.HINT(liquid, z)
        return Hc + He + self.HWALEVAP(liquid, z) + self.HWALHEAT(z)

    def FGRAV(self, liquid, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        RHOV = self.fluid.RHOV(self.H[z])
        return -self.inputSet.model.G * math.cos(geom.ANGLE * math.pi / 180) * RHOV * self.VF(liquid, z) * geom.AREA

    def FBUOY(self, liquid, z=None):
        z = self._z(z)
        return self.inputSet.geometry.AREA * self.VF(liquid, z) * self.mix.DPDZ(z)

    def TAUW(self, z=None):
        return self.mix.TAUW(self._z(z))

    def FWALL(self, liquid, z=None):
        z = self._z(z)
        return -self.VF(liquid, z) * self.TAUW(z) * np.sum(self.inputSet.geometry.PERIM)

    def CD(self, liquid, z=None):
        z = self._z(z)
        Re = np.array(self.REL(liquid, z), copy=True)
        Re[Re <= 1e-3] = 1e-3
        model = self.inputSet.model
        d = model.BUBBLEDRAG
        if d == E.BUBBLEDRAG.CONSTANT:
            cd = np.full((z.size, 1), model.BUBBLEDRAGCOEF)
        elif d == E.BUBBLEDRAG.STOKES:
            cd = 24 / Re
        elif d == E.BUBBLEDRAG.VISCOUS:
            cd = 24 / Re * (1 + 0.15 * Re ** 0.687)
        else:
            mult = math.sqrt(2) / 3 * liquid.VF(self, z) ** 2
            cd = self.VISC(liquid, z) * Re * mult
        return fmin(cd, 1)

    def FDRAG(self, liquid, z=None):
        return -liquid.FDRAG(self, self._z(z))

    def FINTEVAP(self, liquid, z=None):
        z = self._z(z)
        return sum2(self.MINTEVAP(liquid, z)) * (liquid.U[z] - self.U[z])

    def FWALEVAP(self, liquid, z=None):
        z = self._z(z)
        return sum2(self.MWALEVAP(liquid, z)) * (liquid.U[z] - self.U[z])

    def FTOT(self, liquid, z=None):
        z = self._z(z)
        return (self.FGRAV(liquid, z) + self.FBUOY(liquid, z) + self.FWALL(liquid, z)
                + self.FDRAG(liquid, z) + self.FINTEVAP(liquid, z) + self.FWALEVAP(liquid, z))
