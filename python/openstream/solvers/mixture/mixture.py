"""Port of ``+Solvers/+Mixture/Mixture.m``.

Faithfulness notes
------------------
* Setting ``W`` or ``H`` (the full vector) triggers recalculation of the cached
  derived properties only at the nodes whose value changed (all nodes if
  none changed), exactly like the MATLAB ``set.W``/``set.H`` methods.
* Cached arrays (``mflux``, ``xeq`` ...) grow like MATLAB arrays.
* ``zIdx`` arguments are 0-based; ``None`` means all nodes.
* MATLAB ``min``/``max`` ignore NaN: ``np.fmin``/``np.fmax`` are used.
"""

from __future__ import annotations

import math

import numpy as np

from ... import input_enums as E
from ...mlab import grow_assign, idx as _idx, interp1
from ..base import AbstractField, copy_struct

fmax = np.fmax
fmin = np.fmin


def sum2(a):
    return np.sum(a, axis=1, keepdims=True)


def lin_take(A, z):
    """MATLAB ``A(zIdx)`` with column-major linear indexing; returns (k,1)."""
    A = np.asarray(A)
    return A.reshape(-1, order="F")[z].reshape(-1, 1)


def mask_assign(dst, mask, src):
    """MATLAB ``dst(mask) = src(mask)`` (column-major, shapes may differ)."""
    dst = np.array(dst, copy=True)
    mask = np.asarray(mask, dtype=bool)
    lin = np.flatnonzero(mask.reshape(-1, order="F"))
    if lin.size == 0:
        return dst
    srcf = np.asarray(src).reshape(-1, order="F")
    dstf = dst.reshape(-1, order="F")
    dstf[lin] = srcf[lin]
    return dstf.reshape(dst.shape, order="F")


class Mixture(AbstractField):
    flowProperties = ("MRM", "W", "P", "H", "DP", "DPSUM", "MDER", "ITR", "NEARWALL", "cbt", "mfbt")

    def __init__(self, inputSet=None, fluid=None):
        self.NZ = 0
        self.NTIME = 0
        self.TIME = 0.0
        self.DT = 0.0
        self.TIDX = 1
        self.Z = np.ones((1, 1))
        self.DZ = 0.0
        self.HFLUX = np.ones((1, 1))
        self._W = np.ones((1, 1))
        self.P = np.full((1, 1), 7e6)
        self._H = np.full((1, 1), 1e6)
        self.DP = {}
        self.DPSUM = {}
        self.MDER = {}
        self.MRM = {}
        self.NEARWALL = {}
        self.ITR = {}
        self.liquid = None
        self.vapor = None
        self.inputSet = inputSet
        self.fluid = fluid
        self.mixFull = None
        self.solver = None
        self.cbt = np.zeros((1, 1), dtype=bool)
        self.mfbt = np.zeros((1, 1), dtype=bool)
        # private caches
        self.mflux = np.ones((1, 1))
        self.xeq = np.ones((1, 1))
        self.x = np.ones((1, 1))
        self.vf = np.ones((1, 1))
        self.chf = np.zeros((0, 0))
        self.rho = np.ones((1, 1))
        self.up = np.ones((1, 1))
        self.oafidx_const = None
        self.sigm_const = None
        self.relaxtevap = np.zeros((0, 0))
        self.relaxtcond = np.zeros((0, 0))
        self.nearwalltrelax = np.zeros((0, 0))

    def _post_copy(self):
        from .phases import Liquid, Vapor
        self.liquid = Liquid(self)
        self.vapor = Vapor(self)

    def _z(self, z):
        return _idx(z, self.NZ)

    # ------------------------------------------------------------------
    # Setters with dependent-property recalculation
    # ------------------------------------------------------------------
    @property
    def W(self):
        return self._W

    @W.setter
    def W(self, val):
        val = np.asarray(val, dtype=float).reshape(-1, 1)
        old = self._W
        if old.size == val.size:
            z = np.flatnonzero(old.ravel() != val.ravel())
        else:
            z = np.arange(val.size)
        if z.size == 0:
            z = np.arange(self.NZ)
        self._W = val
        self.MFLUX_CALC(z)

    @property
    def H(self):
        return self._H

    @H.setter
    def H(self, val):
        val = np.asarray(val, dtype=float).reshape(-1, 1)
        old = self._H
        if old.size == val.size:
            z = np.flatnonzero(old.ravel() != val.ravel())
        else:
            z = np.arange(val.size)
        if z.size == 0:
            z = np.arange(self.NZ)
        self._H = val
        self.RHO_CALC(z)

    def setW(self, z, v):
        new = self._W.copy()
        new[z] = v
        self.W = new

    def setH(self, z, v):
        new = self._H.copy()
        new[z] = v
        self.H = new

    # cached accessors -------------------------------------------------
    def _cached(self, arr, z):
        if z is None:
            if arr.shape[0] > self.NZ:
                return arr[: self.NZ]
            return arr
        return arr[self._z(z)]

    def MFLUX(self, z=None):
        return self._cached(self.mflux, z)

    def XEQ(self, z=None):
        return self._cached(self.xeq, z)

    def X(self, z=None):
        return self._cached(self.x, z)

    def VF(self, z=None):
        return self._cached(self.vf, z)

    def RHO(self, z=None):
        return self._cached(self.rho, z)

    def UP(self, z=None):
        return self._cached(self.up, z)

    def CHF(self, z=None):
        if z is None:
            return self.chf
        return self.chf[self._z(z), :]

    def CBT(self, z=None):
        if z is None:
            return self.cbt
        return self.cbt[self._z(z), :]

    def MFBT(self, z=None):
        if z is None:
            return self.mfbt
        return self.mfbt[self._z(z), :]

    def RELAXTEVAP(self, z=None):
        if z is None:
            return self.relaxtevap
        return lin_take(self.relaxtevap, self._z(z))

    def RELAXTCOND(self, z=None):
        if z is None:
            return self.relaxtcond
        return lin_take(self.relaxtcond, self._z(z))

    # ------------------------------------------------------------------
    # Transport / thermodynamics
    # ------------------------------------------------------------------
    def LHGR(self, z=None):
        z = self._z(z)
        return self.inputSet.geometry.PERIM * self.HFLUX[z, :]

    def MU(self, z=None):
        z = self._z(z)
        X = self.X(z)
        return X * self.fluid.MUV(self.vapor.H(z)) + (1 - X) * self.fluid.MUL(self.liquid.H(z))

    def U(self, z=None):
        z = self._z(z)
        return self._W[z] / self.RHO(z) / self.inputSet.geometry.AREA

    def MCT(self, z=None):
        z = self._z(z)
        U = self.U(z)
        return (U - self.UP(z)) * self._W[z] / U

    def JL(self, z=None):
        z = self._z(z)
        return (1 - self.X(z)) * self.MFLUX(z) / self.fluid.RHOL(self.liquid.H(z))

    def JG(self, z=None):
        z = self._z(z)
        return self.X(z) * self.MFLUX(z) / self.fluid.RHOV(self.vapor.H(z))

    def HM(self, z=None):
        z = self._z(z)
        C = self.vapor.C(z)
        return C * self.vapor.H(z) + (1 - C) * self.liquid.H(z)

    def ECT(self, z=None):
        z = self._z(z)
        return (self.HM(z) - self._H[z]) * self._W[z] / self.U(z)

    def T(self, z=None):
        z = self._z(z)
        return self.fluid.T(self._H[z])

    def KDIST(self, z=None):
        z = self._z(z)
        kloc = np.concatenate([[0.0], np.atleast_1d(self.inputSet.model.KLOC)])
        Z = np.asarray(self.Z).ravel()
        out = np.empty((z.size, 1))
        for i, k in enumerate(z):
            dz = Z[k] - kloc
            out[i, 0] = np.min(dz[dz >= 0])
        return out

    def _kloc_ind(self):
        Z = np.asarray(self.Z).reshape(-1, 1)
        kloc = np.atleast_1d(self.inputSet.model.KLOC).reshape(1, -1)
        d = np.abs(Z - kloc)
        return np.argmin(np.where(np.isnan(d), np.inf, d), axis=0)

    def KIDX(self, z=None):
        z = self._z(z)
        ind = self._kloc_ind()
        return ind[np.isin(ind, z)]

    def KLOCZ(self, z=None):
        ind = self.KIDX(z)
        return np.asarray(self.Z).ravel()[ind]

    # ------------------------------------------------------------------
    # Momentum transfer / pressure drop
    # ------------------------------------------------------------------
    def RE(self, z=None):
        z = self._z(z)
        return 4 * self._W[z] / self.MU(z) / np.sum(self.inputSet.geometry.PERIM)

    def REL(self, z=None):
        z = self._z(z)
        return 4 * self._W[z] / self.fluid.MUL(self.liquid.H(z)) / np.sum(self.inputSet.geometry.PERIM)

    def FW(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        if m.SPMTM == "BLASIUS":
            return m.FRICTION[0] * self.RE(z) ** m.FRICTION[1] + m.FRICTION[2]

    def FWL(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        if m.SPMTM == "BLASIUS":
            return m.FRICTION[0] * self.REL(z) ** m.FRICTION[1] + m.FRICTION[2]

    def PHI2F(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        RHOL = self.fluid.RHOL(self.liquid.H(z))
        RHOV = self.fluid.RHOV(self.vapor.H(z))
        if m.TPFM == "HOMOGENEOUS":
            return (1 + self.X(z) * (RHOL / RHOV - 1)) * (self.FW(z) / self.FWL(z))
        if m.TPFM == "SLIP":
            return (RHOL / self.RHO(z)) * (self.FW(z) / self.FWL(z))
        if m.TPFM == "EPRI":
            Pcrit = self.fluid.PCRIT
            Press = self.fluid.PRESSURE
            G = self.MFLUX(z) * 737.3381e-6
            XCF = 1.02 * self.X(z) ** 0.825 * G ** -0.45
            if Press < 4.137e6:
                XCF = XCF / 1.02 * 0.357 * (1 + 10 * Press / Pcrit)
            return 1 + (RHOL / RHOV - 1) * XCF

    def TAUW(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        RHOL = self.fluid.RHOL(self.liquid.H(z))
        tauw = 0.5 * (self.FWL(z) / 4) / RHOL * self.MFLUX(z) ** 2 * self.PHI2F(z)
        tauw = np.tile(tauw, (1, geom.NWALL))
        idxbt = self.CBT(z) | self.MFBT(z)
        if np.any(idxbt):
            m = self.inputSet.model
            if m.BTMTM == "TPFM":
                taubt = tauw
            else:
                taubt = self.vapor.TAUW(z)
            tauw = mask_assign(tauw, idxbt, taubt)
        return tauw

    def KLOSS(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        kloss = np.zeros((np.size(self.Z), 1))
        ind = self._kloc_ind()
        kl = np.atleast_1d(m.KLOSS)
        if kl.size == 1:
            kloss[ind, 0] = kl[0]
        else:
            for i, j in enumerate(ind):
                kloss[j, 0] = kl[i]
        return kloss[z]

    def PHI2K(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        RHOL = self.fluid.RHOL(self.liquid.H(z))
        RHOV = self.fluid.RHOV(self.vapor.H(z))
        if m.TPKM == "HOMOGENEOUS":
            return 1 + self.X(z) * (RHOL / RHOV - 1)
        if m.TPKM == "SLIP":
            return RHOL / self.RHO(z)
        if m.TPKM == "ROMIE":
            X = self.X(z)
            VF = self.VF(z)
            return X ** 2 / fmax(1e-6, VF) * (RHOL / RHOV) + (1 - X) ** 2 / fmax(1e-6, 1 - VF)

    def DPGRAV(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        return -self.inputSet.model.G * math.cos(geom.ANGLE * math.pi / 180) * self.RHO(z) * self.DZ

    def DPWALL(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        return -sum2(geom.PERIM * self.TAUW(z)) / geom.AREA * self.DZ

    def DPACCZ(self, z=None):
        z = self._z(z)
        UP = self.UP()
        prev = np.vstack([UP[:1], UP[:-1]])
        deltaUP = UP - prev
        return -self._W[z] / self.inputSet.geometry.AREA * deltaUP[z]

    def DPACCT(self, UPold, z=None):
        z = self._z(z)
        UP = self.UP(z)
        return -self.RHO(z) * (UP - UPold) * self.DZ / self.DT

    def DPACCS(self, MCTold, z=None):
        z = self._z(z)
        MCT = self.MCT(z)
        return -1 / self.inputSet.geometry.AREA * (MCT - MCTold) * self.DZ / self.DT

    def DPK(self, z=None):
        z = self._z(z)
        RHOL = self.fluid.RHOL(self.liquid.H(z))
        return -0.5 * self.KLOSS(z) / RHOL * self.MFLUX(z) ** 2 * self.PHI2K(z)

    def DPTOT(self, UPold, MCTold, z=None):
        z = self._z(z)
        return (self.DPGRAV(z) + self.DPWALL(z) + self.DPACCZ(z) + self.DPACCT(UPold, z)
                + self.DPACCS(MCTold, z) + self.DPK(z))

    def DPPARTS(self, UPold, MCTold, z=None):
        z = self._z(z)
        return {
            "GRAV": self.DPGRAV(z), "WALL": self.DPWALL(z), "ACCZ": self.DPACCZ(z),
            "ACCT": self.DPACCT(UPold, z), "ACCS": self.DPACCS(MCTold, z), "K": self.DPK(z),
            "TOT": self.DPTOT(UPold, MCTold, z),
        }

    # ------------------------------------------------------------------
    # Wall heat transfer / boiling transition
    # ------------------------------------------------------------------
    def CBTZ(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        idxbt = self.CBT() | self.MFBT()
        cbtz = np.zeros((self.NZ, geom.NWALL))
        Z = np.asarray(self.Z).ravel()
        for k in range(geom.NWALL):
            ind = np.flatnonzero(np.diff(idxbt[:, k].astype(int)) == 1)
            upZ = Z.copy()
            for i in ind:
                upZ[i:] = upZ[i]
            cbtz[:, k] = Z[z] - upZ[z]
        return cbtz

    def CBTIDX(self):
        r = np.flatnonzero(np.any(self.CBT(), axis=1))
        return int(r[0]) if r.size else np.nan

    def HWALLBOIL(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        if m.TPHTM == "THOM":
            q = self.HFLUX[z, :] + 1e-6
            Tb = self.liquid.T(z)
            h = q / (self.fluid.TSAT - Tb + 22.5 * (q / 1e6) ** 0.5 * np.exp(-self.P[z] / 1e6 / 8.7))
        return fmax(0, h)

    def HWALLPOSTCBT(self, twall, z=None):
        z = self._z(z)
        fld = self.fluid
        m = self.inputSet.model
        geom = self.inputSet.geometry
        TSAT = fld.TSAT
        PRG = fld.PRANDTLG
        KG = fld.KG
        RHOG = fld.RHOG
        RHOF = fld.RHOF
        MUG = fld.MUG
        mdl = m.BTHTM
        if mdl == "VAPOR":
            hwallbt = self.vapor.HWALL(twall, z)
            Tbv = self.vapor.T(z)
        elif mdl == "DOUGALL":
            Xe = fmin(1, fmax(0, self.XEQ(z)))
            U = self.MFLUX(z) * (Xe / RHOG + (1 - Xe) / RHOF)
            REG = RHOG * U * geom.HDIAM / MUG
            NU = 0.023 * REG ** 0.8 * PRG ** 0.4
            hwallbt = NU * (KG / geom.HDIAM)
            Tbv = fmax(fld.TSAT, self.T(z))
        elif mdl == "BISHOP":
            Xe = fmin(1, fmax(0, self.XEQ(z)))
            RHOGRHOB = Xe + (1 - Xe) * (RHOG / RHOF)
            RHOGRHOL = RHOG / RHOF
            Tf = fmax(TSAT + 10, (TSAT + twall) / 2)
            hf = fld.H(Tf)
            MUf = fld.MUV(hf)
            Kf = fld.KV(hf)
            PRf = fld.PRANDTLV(hf)
            REf = self.MFLUX(z) * geom.HDIAM / MUf
            NU = 0.0193 * REf ** 0.80 * PRf ** 1.23 * RHOGRHOB ** 0.68 * RHOGRHOL ** 0.068
            hwallbt = NU * Kf / geom.HDIAM
            Tbv = fmax(fld.TSAT, self.T(z))
        elif mdl == "MOECK":
            coef = m.MOECKCOEF
            Xe = fmin(1, fmax(0, self.XEQ(z)))
            REG = self.MFLUX(z) * geom.HDIAM / MUG
            REG = REG * (Xe + (RHOG / RHOF) * (1 - Xe))
            Y = 1 - 0.1 * (RHOF / RHOG - 1) ** 0.4 * (1 - Xe) ** 0.4
            Tw = fmax(TSAT + 10, twall)
            PRW = fld.PRANDTLV(fld.H(Tw))
            NU = coef[0] * REG ** coef[1] * PRW ** coef[2] * Y ** coef[3]
            hwallbt = NU * (KG / geom.HDIAM)
            Tbv = fmax(fld.TSAT, self.T(z))
        elif mdl == "DELORME":
            a1, a2, a3, a4 = 0.13864, 0.2031, 0.20006, -0.09232
            b0, b1, b2 = 1.3072, -1.0833, 0.8455
            CPG = fld.CPG
            HF = fld.HF
            HG = fld.HG
            HFG = fld.HFG
            RHOV = RHOG
            X1 = fmin(1, fmax(0, self.XEQ(z)))
            VFHOM = X1 * RHOF / (X1 * RHOF + (1 - X1) * RHOV)
            REHOM = self.MFLUX(z) * geom.HDIAM * X1 / MUG / VFHOM
            Xe = fmax(0, self.XEQ(z))
            Phi = (a1 * PRG ** a2 * REHOM ** a3 * (self.HFLUX[z, :] * geom.HDIAM * CPG / KG / HFG) ** a4
                   * (b0 + b1 * Xe + b2 * Xe ** 2))
            Phi = fmin(math.pi / 2, fmax(0, Phi))
            HVa = fmax(HG, self._H[z]) + HFG * np.exp(-np.tan(Phi)) * np.exp(-(3 * VFHOM) ** (-4))
            Xa = HFG * Xe / (HVa - HF)
            TVa = fld.T(HVa)
            Tf = fmax(TSAT + 10, (TVa + twall) / 2)
            Hf = fld.H(Tf)
            RHOV = fld.RHOV(HVa)
            REV = self.MFLUX(z) * geom.HDIAM / fld.MUV(Hf) * (Xa + (RHOV / RHOF) * (1 - Xa))
            PRF = fld.PRANDTLV(Hf)
            NU = 0.008348 * REV ** 0.8774 * PRF ** 0.6112
            KVF = fld.KV(Hf)
            hwallbt = NU * (KVF / geom.HDIAM)
            Tbv = TVa
        elif mdl == "CONDIEIV":
            Xe = fmin(1, fmax(0, self.XEQ(z)))
            REG = self.MFLUX(z) * geom.HDIAM / MUG
            KGk = KG / 1e3
            Tw = fmax(TSAT + 10, twall)
            PRW = fld.PRANDTLV(fld.H(Tw))
            hwallbt = (0.00128 * KGk ** 0.4593 * PRW ** 2.2598 / geom.HDIAM ** 0.8095 / (1 + Xe) ** 2.0514
                       * REG ** (0.6249 + 0.2043 * np.log(Xe + 1)))
            hwallbt = hwallbt * 1e3
            Tbv = fmax(fld.TSAT, self.T(z))
        Tbv = np.asarray(Tbv, dtype=float)
        if Tbv.ndim < 2:
            Tbv = Tbv.reshape(-1, 1)
        # MATLAB: Tbv = repmat(Tbv, geom.NWALL) (n x n tiling)
        Tbv = np.tile(Tbv, (geom.NWALL, geom.NWALL))
        return hwallbt, Tbv

    def HWALL(self, twall, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        hsp = self.liquid.HWALL(twall, z)
        hboil = self.HWALLBOIL(z)
        hwall = fmax(hsp, hboil)
        Tbv = np.full((z.size, geom.NWALL), self.fluid.TSAT)
        idxbt = self.CBT(z) | self.MFBT(z)
        if np.any(idxbt):
            hwallbt, Tbvbt = self.HWALLPOSTCBT(twall, z)
            hwall = mask_assign(hwall, idxbt, hwallbt)
            Tbv = mask_assign(Tbv, idxbt, Tbvbt)
        return hwall, Tbv

    def TWALL(self, z=None, return_bulk=False):
        z = self._z(z)
        geom = self.inputSet.geometry
        q = self.HFLUX[z, :]
        Tbl = np.tile(self.liquid.T(z), (1, geom.NWALL))
        idxbt = self.CBT(z) | self.MFBT(z)
        twall = Tbl
        MaxErr = 0.1
        err = np.nan
        Tbv = None
        for _ in range(20):
            twold = twall
            hwall, Tbv = self.HWALL(twall, z)
            twall = Tbl + q / hwall
            twallcbt = Tbv + q / hwall
            twall = mask_assign(twall, idxbt, twallcbt)
            d = np.abs(twall.ravel(order="F") - twold.ravel(order="F"))
            err = np.nan if np.all(np.isnan(d)) else np.nanmax(d)
            if err < MaxErr:
                break
        if err > MaxErr:
            print(f"Solvers.Mixture.Mixture Wall temperature : not converged -> err = {err:0.4f}")
        if return_bulk:
            tbulk = mask_assign(Tbl, idxbt, Tbv)
            return twall, tbulk
        return twall

    # ------------------------------------------------------------------
    # Interfacial and wall mass/energy exchange
    # ------------------------------------------------------------------
    def WWALL(self, z=None):
        z = self._z(z)
        return self.inputSet.geometry.RWALL * self._W[z]

    def KTRELAX(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        kt = np.full((np.size(self.Z), 1), np.nan)
        ind = self._kloc_ind()
        v = np.atleast_1d(m.KTRELAX)
        if v.size == 1:
            kt[ind, 0] = v[0]
        else:
            for i, j in enumerate(ind):
                kt[j, 0] = v[i]
        return kt[z]

    def RELAXT(self, z=None):
        z = self._z(z)
        WVeq = self.WWALL(z) * self.XEQ(z)
        Wint = WVeq - self.MRM["WV"][z, :]
        tcond = self.RELAXTCOND(z)
        tevap = self.RELAXTEVAP(z)
        return (Wint < 0).astype(float) * tcond + (Wint >= 0).astype(float) * tevap

    def MINT(self, z=None):
        z = self._z(z)
        UVeq = self.vapor.U(z)
        WVeq = self.WWALL(z) * self.XEQ(z)
        Wint = WVeq - self.MRM["WV"][z, :]
        Mcond = fmin(0, Wint / UVeq / self.RELAXTCOND(z))
        Mevap = fmax(0, Wint / UVeq / self.RELAXTEVAP(z))
        return Mcond, Mevap

    def MINTEVAP(self, z=None):
        return self.MINT(z)[1]

    def MINTCOND(self, z=None):
        return self.MINT(z)[0]

    def MTRANSV(self, z=None):
        z = self._z(z)
        UVeq = self.vapor.U(z)
        WVeq = sum2(self.MRM["WV"][z, :]) * (self.WWALL(z) / self._W[z])
        Wtrans = WVeq - self.MRM["WV"][z, :]
        return Wtrans / UVeq / 0.01

    def WALEVAPRATIO(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        xsub, xsat, n = m.WBOILINGXSUB, m.WBOILINGXSAT, m.WBOILINGN
        xeq = self.XEQ(z)
        r = ((fmin(xsat, fmax(xsub, xeq)) - xsub) / (xsat - xsub)) ** n
        idxbt = self.CBT(z) | self.MFBT(z)
        return r * (~idxbt).astype(float)

    def MWALEVAP(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        if m.INTTRANSH == "BULK":
            HFG = self.MRM["HV"][z, :] - self.liquid.H(z)
        else:
            HFG = self.fluid.HG - self.liquid.H(z)
        Mwall = self.LHGR(z) / HFG
        return self.WALEVAPRATIO(z) * Mwall

    def MTOT(self, z=None):
        z = self._z(z)
        Mcond, Mevap = self.MINT(z)
        return Mcond + Mevap + self.MWALEVAP(z)

    def HINT(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        Mcond, Mevap = self.MINT(z)
        HV = self.MRM["HV"][z, :]
        if self.inputSet.model.INTTRANSH == "BULK":
            Hcond = np.zeros((z.size, geom.NWALL))
            Hevap = Mevap * (self.liquid.H(z) - HV)
        else:
            Hcond = Mcond * (self.fluid.HG - HV)
            Hevap = Mevap * (self.fluid.HF - HV)
        return Hcond, Hevap

    def HINTEVAP(self, z=None):
        return self.HINT(z)[1]

    def HINTCOND(self, z=None):
        return self.HINT(z)[0]

    def HWALEVAP(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        if self.inputSet.model.INTTRANSH == "BULK":
            return np.zeros((z.size, geom.NWALL))
        Mwalevap = self.MWALEVAP(z)
        HV = self.MRM["HV"][z, :]
        return Mwalevap * (self.fluid.HG - HV)

    def HWALHEAT(self, z=None):
        z = self._z(z)
        idxbt = self.CBT(z) | self.MFBT(z)
        return idxbt.astype(float) * self.LHGR(z)

    def HTOT(self, z=None):
        z = self._z(z)
        Hcond, Hevap = self.HINT(z)
        return Hcond + Hevap + self.HWALEVAP(z) + self.HWALHEAT(z)

    def HVTOT(self, z=None):
        z = self._z(z)
        WV = sum2(self.MRM["WV"][z, :])
        Htot = sum2(self.HTOT(z))
        Hvtot = Htot / WV
        Hvtot[WV <= 1e-8] = 0
        return Hvtot

    # ------------------------------------------------------------------
    # MRM modelling
    # ------------------------------------------------------------------
    def FOURIERCOND(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        m = self.inputSet.model
        fld = self.fluid
        HDIAM = geom.HDIAM
        X = np.atleast_1d(m.RELAXX)
        dg0, n, dvf, b = m.RELAXCONDCOEF
        Xeq = self.XEQ(z)
        tr = m.THERMALRELAX
        if tr == E.THERMALRELAX.FOURIERX:
            FO = np.atleast_1d(m.RELAXCONDFO)[: X.size]
            Fo = interp1(X, FO, Xeq, "linear", "extrap")
            Fo[Xeq < X[0]] = FO[0]
            Fo[Xeq > X[-1]] = FO[-1]
        elif tr == E.THERMALRELAX.TIMEX:
            T = np.atleast_1d(m.RELAXCONDT)[: X.size]
            t = interp1(X, T, Xeq, "linear", "extrap")
            t[Xeq < X[0]] = T[0]
            t[Xeq > X[-1]] = T[-1]
            ALPHAL = fld.ALPHAL(self.liquid.H(z))
            Fo = t * ALPHAL / HDIAM ** 2
        elif tr == E.THERMALRELAX.VOID:
            VF = self.vapor.VF(z)
            deltaX = self.XEQ(z) - self.MRM["X"][z, :]
            Fo = 1 / (VF + dvf) ** n / np.abs(deltaX) ** b * (dg0 / HDIAM) ** 2
        elif tr == E.THERMALRELAX.HOMOGENEOUS:
            RHOL = fld.RHOL(self.liquid.H(z))
            RHOV = fld.RHOV(self.vapor.H(z))
            Xl = self.liquid.X(z)
            Fo = (RHOV / RHOL) * Xl / fmax(1 - Xl, dvf) / 12 * (dg0 / HDIAM) ** 2
        elif tr == E.THERMALRELAX.FOURIER:
            L, Re0, n2, p = m.RELAXCONDFOCOEF[:4]
            Rel = self.liquid.RE(z)
            qks = fld.QK / fld.QKMAX
            Fo = L * (Re0 / Rel) ** n2 * qks ** p
            Fo = fmax(2e-6, Fo)
        return Fo

    def FOURIEREVAP(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        m = self.inputSet.model
        fld = self.fluid
        HDIAM = geom.HDIAM
        X = np.atleast_1d(m.RELAXX)
        dl0, n, dvf, b = m.RELAXEVAPCOEF
        Xeq = self.XEQ(z)
        tr = m.THERMALRELAX
        if tr == E.THERMALRELAX.FOURIERX:
            FO = np.atleast_1d(m.RELAXEVAPFO)[: X.size]
            Fo = interp1(X, FO, Xeq, "linear", "extrap")
            Fo[Xeq < X[0]] = FO[0]
            Fo[Xeq > X[-1]] = FO[-1]
        elif tr == E.THERMALRELAX.TIMEX:
            T = np.atleast_1d(m.RELAXEVAPT)[: X.size]
            t = interp1(X, T, Xeq, "linear", "extrap")
            t[Xeq < X[0]] = T[0]
            t[Xeq > X[-1]] = T[-1]
            ALPHAV = fld.ALPHAV(self.vapor.H(z))
            Fo = t * ALPHAV / HDIAM ** 2
        elif tr == E.THERMALRELAX.VOID:
            VF = self.liquid.VF(z)
            deltaX = self.XEQ(z) - self.MRM["X"][z, :]
            Fo = 1 / (VF + dvf) ** n / np.abs(deltaX) ** b * (dl0 / HDIAM) ** 2
        elif tr == E.THERMALRELAX.HOMOGENEOUS:
            VF = self.liquid.VF(z)
            cbtIdx = self.CBTIDX()
            if isinstance(cbtIdx, float) and np.isnan(cbtIdx):
                cbtIdx = z
            VF0 = self.liquid.VF(cbtIdx)
            dl = dl0 * (VF / VF0) ** n
            Fo = (1 - VF) / (VF + dvf) / 12 * (dl / HDIAM) ** 2
        elif tr == E.THERMALRELAX.FOURIER:
            L, Re0, n2, p, D0, q = m.RELAXEVAPFOCOEF[:6]
            Rev = self.vapor.RE(z)
            qks = fld.QK / fld.QKMAX
            Fo = L * (Re0 / Rev) ** n2 * qks ** p
            Fo = Fo * max(HDIAM / D0, (HDIAM / D0) ** q)
            Fo = fmax(2e-6, Fo)
        return Fo

    # ------------------------------------------------------------------
    # Near-wall modelling
    # ------------------------------------------------------------------
    def NEARWALLTRELAX(self, z=None):
        if z is None:
            return self.nearwalltrelax
        return lin_take(self.nearwalltrelax, self._z(z))

    def NEARWALLRATIO(self):
        return self.inputSet.model.NEARWALLRATIO

    def WNEARWALL(self, z=None):
        z = self._z(z)
        return self.WWALL(z) * self.NEARWALLRATIO()

    def ANEARWALL(self):
        geom = self.inputSet.geometry
        return self.NEARWALLRATIO() * geom.RWALL * geom.AREA

    def HNEARWALLEQ(self, z=None, skipAdjustments=False):
        z = self._z(z)
        m = self.inputSet.model
        h = self._H[z]
        if m.NEARWALLH == E.NEARWALLH.RATIO:
            ratio = m.NEARWALLHRATIO
        else:
            G1, n = 900, 0.35
            ratio = fmax(1, (self.MFLUX(z) / G1) ** n)
        heq = ratio * h
        if not skipAdjustments:
            sel = np.isin(z, self.KIDX())
            heq = np.array(heq, copy=True)
            heq[sel] = h[sel]
            heq = self.AFDISTR(h, heq, z)
        return heq

    # ------------------------------------------------------------------
    # Onset of annular flow
    # ------------------------------------------------------------------
    def OAFX(self, z=None):
        z = self._z(z)
        m = self.inputSet.model
        HDIAM = self.inputSet.geometry.HDIAM
        MFLUX = self.MFLUX(z)
        RHOF = self.fluid.RHOF
        RHOG = self.fluid.RHOG
        DELTARHO = RHOF - RHOG
        SIG = self.fluid.SIGMA
        if m.OAF == E.OAF.WALLIS:
            return (0.6 + 0.4 * math.sqrt(m.G * HDIAM * DELTARHO * RHOF) / MFLUX) / (0.6 + math.sqrt(RHOF / RHOG))
        if m.OAF == E.OAF.WALLIS_SIMP:
            return math.sqrt(m.G * HDIAM * DELTARHO * RHOG) / MFLUX
        if m.OAF == E.OAF.LEVITAN:
            return 2.7 * (RHOG * SIG / MFLUX ** 2 / HDIAM) ** (1 / 4) * (RHOG / RHOF) ** (1 / 3)

    def OAFIDX(self):
        """0-based index of the onset of annular flow node."""
        if self.mixFull is not None:
            o = self.mixFull.OAFIDX()
            if self.isResampledSubset():
                zf = np.asarray(self.mixFull.Z).ravel()[o]
                cand = np.flatnonzero(np.asarray(self.Z).ravel() <= zf)
                return int(cand[-1]) if cand.size else 0
            if o > self.NZ - 1:
                o = self.NZ - 1
            return o
        if self.oafidx_const is not None:
            return self.oafidx_const
        cand = np.flatnonzero((self.XEQ() <= self.OAFX()).ravel())
        o = int(cand[-1]) if cand.size else 0
        self.oafidx_const = o
        return o

    def OAFZ(self):
        return np.asarray(self.Z).ravel()[self.OAFIDX()]

    def OAFWL(self):
        return float(self.liquid.W(self.OAFIDX())[0, 0])

    def AFFNC(self, z=None):
        z = self._z(z)
        if self.mixFull is not None:
            if self.isResampledSubset():
                afFull = self.mixFull.AFFNC()
                off = self.solver.zIdx_offset  # 1-based start node
                fullIdx0 = (off - 1) + z * (self.DZ / self.mixFull.DZ)
                af = interp1(np.arange(np.size(afFull), dtype=float), np.asarray(afFull).ravel(),
                             fullIdx0, "linear", "extrap")
                return af.reshape(-1, 1)
            # NOTE: MATLAB uses zIdx + offset here (vs offset-1 in AFDISTR)
            return self.mixFull.AFFNC(z + self.solver.zIdx_offset)
        m = self.inputSet.model
        geom = self.inputSet.geometry
        p = np.asarray(m.OAFTRANSITION, dtype=float) * (m.NNODES / geom.LENGTH)
        return self._sigm(z, (p[0], (self.OAFIDX() + 1) + p[1]))

    def AFDISTR(self, param1, param2, z=None):
        z = self._z(z)
        if self.mixFull is not None and not self.isResampledSubset():
            zf = z + self.solver.zIdx_offset - 1
            return self.mixFull.AFDISTR(param1, param2, zf)
        affnc = self.AFFNC(z)
        return (1 - affnc) * param1 + affnc * param2

    def isResampledSubset(self):
        return (self.mixFull is not None and
                abs(self.DZ - self.mixFull.DZ) > 1e-12 * max(self.DZ, self.mixFull.DZ))

    def _sigm(self, z, p):
        if self.sigm_const is None:
            zs = np.arange(1, self.NZ + 1, dtype=float).reshape(-1, 1)
            self.sigm_const = 1 / (1 + np.exp(-p[0] * (zs - p[1])))
        return self.sigm_const[z]

    # ------------------------------------------------------------------
    # Cached property calculations
    # ------------------------------------------------------------------
    def _set_cache(self, name, z, values):
        arr = getattr(self, name)
        values = np.asarray(values, dtype=float)
        if values.ndim == 0:
            values = np.full((z.size, 1), float(values))
        elif values.ndim == 1:
            values = values.reshape(-1, 1)
        setattr(self, name, grow_assign(arr, z, values))

    def MFLUX_CALC(self, z):
        self._set_cache("mflux", z, self._W[z] / self.inputSet.geometry.AREA)

    def XEQ_CALC(self, z):
        self._set_cache("xeq", z, (self._H[z] - self.fluid.HF) / self.fluid.HFG)

    def X_CALC(self, z):
        self.XEQ_CALC(z)
        if self.X().size <= 1:
            self._set_cache("x", z, fmax(self.xeq[z], 0))
            return
        m = self.inputSet.model
        geom = self.inputSet.geometry
        mdl = m.THERMALNONEQ
        if mdl == "EQUILIBRIUM":
            self._set_cache("x", z, fmax(self.xeq[z], 0))
        elif mdl == "SAHAZUBER":
            self._set_cache("x", z, fmax(self.xeq[z], 0))
            HDIAM = geom.HDIAM
            HFG = self.fluid.HFG
            KF = self.fluid.KF
            CPL = self.fluid.CPF
            MFLUX = self.MFLUX(z)
            HEATFLUX = sum2(geom.PERIM * self.HFLUX[z, :]) / np.sum(geom.PERIM)
            Pe = MFLUX * (HDIAM * CPL / KF)
            Bo = HEATFLUX / MFLUX / HFG
            xb = -0.0022 * fmin(7e4, Pe) * Bo
            xb = fmax(xb, min(float(self.XEQ(0)[0, 0]), -1e-6))
            sel = (self.xeq[z] > xb).ravel()
            zz = z[sel]
            xbs = xb[sel]
            xe = self.xeq[zz]
            v = xe - xbs * np.exp(xe / xbs - 1)
            self._set_cache("x", zz, v)
            v2 = self.x[zz] / (1 - xbs * np.exp(self.xeq[zz] / xbs - 1))
            self._set_cache("x", zz, v2)
        elif mdl == "EPRI":
            HDIAM = geom.HDIAM
            HFG = self.fluid.HFG
            Hl = self.liquid.H()
            CPL = self.fluid.CPL(Hl)
            KL = self.fluid.KL(Hl)
            PRANDTLL = self.fluid.PRANDTLL(Hl)
            REL = self.liquid.RE()
            qWD = self.HFLUX
            HDB = self.liquid.HWALL(self.TWALL())
            HB = 193 * np.exp(-self.P / 4.344e6)
            conv = 0.29307107 / 0.3048 ** 2 / (5 / 9)
            HB = HB * conv
            CHN = 0.2
            NUHN = CHN * REL ** 0.662 * PRANDTLL
            HHN = NUHN * KL / HDIAM
            qWD = qWD * 3.41 * 0.3048 ** 2
            HDB = HDB / conv
            HB = HB / conv
            HHN = HHN / conv
            A = 4 * HB * (HDB + HHN) ** 2
            B = 2 * HDB ** 2 * (HHN + 0.5 * HDB) + 8 * qWD * HB * (HHN + HDB)
            C = 4 * HB * qWD ** 2 + qWD * HDB ** 2
            Zs = (B - np.sqrt(B ** 2 - 4 * A * C)) / (2 * A)
            Zs = Zs * (5 / 9)
            xd = -CPL * Zs / HFG
            cand = np.flatnonzero(((self.XEQ() - xd) > 0).reshape(-1, order="F"))
            if cand.size == 0:
                self._set_cache("x", z, fmax(self.xeq[z], 0))
            else:
                xdv = xd.reshape(-1, order="F")[cand[0]]
                xdmod = xdv * (1 - np.tanh(1 - self.xeq[z] / xdv))
                xx = (self.xeq[z] - xdmod) / (1 - xdmod)
                self._set_cache("x", z, fmax(xx, 0))
        elif mdl == "MRM":
            self._set_cache("x", z, sum2(self.MRM["WV"][z, :]) / self._W[z])
        self._set_cache("x", z, fmin(self.x[z], 1))

    def VF_CALC(self, z):
        self.X_CALC(z)
        m = self.inputSet.model
        geom = self.inputSet.geometry

        def vfslip(x, S):
            RHOL = self.fluid.RHOL(self.liquid.H(z))
            RHOV = self.fluid.RHOV(self.vapor.H(z))
            return x * RHOL / (x * RHOL + S * (1 - x) * RHOV)

        def vfdrift(C0, ugj):
            JG = self.JG(z)
            return JG / (C0 * (JG + self.JL(z)) + ugj)

        if m.VOID == E.VOID.HOMOGENEOUS:
            self._set_cache("vf", z, vfslip(self.X(z), 1))
        elif m.VOID == E.VOID.SLIP:
            self._set_cache("vf", z, vfslip(self.X(z), m.SLIP))
        elif m.VOID == E.VOID.BESTION:
            C0 = 1.0
            RHOL = self.fluid.RHOL(self.liquid.H(z))
            RHOV = self.fluid.RHOV(self.vapor.H(z))
            ugj = 0.188 * np.sqrt(m.G * geom.HDIAM * (RHOL - RHOV) / RHOV)
            self._set_cache("vf", z, vfdrift(C0, ugj))
        elif m.VOID == E.VOID.EPRI:
            RHOL = self.fluid.RHOL(self.liquid.H(z))
            RHOV = self.fluid.RHOV(self.vapor.H(z))
            SIG = self.fluid.SIGMA
            Pcrit = self.fluid.PCRIT
            Press = self.fluid.PRESSURE
            C1 = 4 / (Press / Pcrit - (Press / Pcrit) ** 2)
            K1 = min(0.8, float(1 / (1 + np.exp(-self.liquid.RE(0)[0, 0] / 1e5))))
            r = (1 + 1.57 * RHOV / RHOL) / (1 - K1)
            K0 = K1 + (1 - K1) * (RHOV / RHOL) ** (1 / 4)

            def L(vf):
                return (1 - np.exp(-C1 * vf)) / (1 - np.exp(-C1))

            def C0f(vf):
                return L(vf) / (K0 + (1 - K0) * vf ** r)

            def ugjf(vf):
                return (1.41 * ((RHOL - RHOV) * SIG * m.G / RHOL ** 2) ** (1 / 4)
                        * ((1 - vf) / (1 + vf)) ** (1 / 2) * math.cos(geom.ANGLE / 180 * math.pi))

            vf = vfslip(self.X(z), 1)
            err = np.inf
            for _ in range(100):
                self._set_cache("vf", z, vfdrift(C0f(vf), ugjf(vf)))
                d = np.abs(self.vf[z] - vf)
                err = np.nanmax(d) if not np.all(np.isnan(d)) else np.nan
                if err < 0.001:
                    break
                vf = self.vf[z]
            if err > 0.001:
                print(f"Solvers.Mixture.Mixture EPRI void model : not converged -> err = {err:0.4f}")

    def CBT_CALC(self, z):
        m = self.inputSet.model
        geom = self.inputSet.geometry
        NZ = self.NZ
        Pr = float(self.P[-1, 0])
        G = self.MFLUX(np.arange(NZ))
        XEQ = self.XEQ(np.arange(NZ))
        D = geom.HDIAM
        if m.CBT in (E.CBT.NONE, E.CBT.ELEVATION):
            chf = np.full((NZ, geom.NWALL), np.nan)
        elif m.CBT == E.CBT.BIASI:
            Pr = Pr / 1.01235e5
            G = G / 10
            D = D * 1e2
            n = 0.6 - 0.2 * float(D >= 1)
            HP = -1.159 + 0.149 * Pr * math.exp(-0.019 * Pr) + 8.99 * Pr / (10 + Pr ** 2)
            YP = 0.7249 + 0.099 * Pr * math.exp(-0.032 * Pr)
            q1 = (3.780e3 / D ** n) / G ** 0.6 * HP * (1 - XEQ)
            q2 = (1.883e3 / D ** n) / G ** (1 / 6) * (YP / G ** (1 / 6) - XEQ)
            chf = np.tile(fmax(q1, q2), (1, geom.NWALL)) * 1e4
        elif m.CBT == E.CBT.BEZRUKOV:
            Pr = Pr / 1e6
            a1, a2, a3, a4, a5, a6 = 0.795, -0.5, 0.105, -0.127, 0.311, -0.0185
            q = a1 * (1 - XEQ) ** (a2 + a3 * Pr) * G ** (a4 + a5 * (1 - XEQ)) * (1 + a6 * Pr)
            chf = np.tile(q, (1, geom.NWALL)) * 1e6
        chf = np.asarray(m.CBTMULT(np.asarray(self.Z, dtype=float)), dtype=float) * chf
        kloc = np.atleast_1d(m.KLOC)
        if np.max(kloc) > 0:
            z0 = self.KDIST()
            z0[np.asarray(self.Z).reshape(-1, 1) < kloc[0]] = 1e6
            chf = (1 + m.CBTKEFFECT[0] * np.exp(m.CBTKEFFECT[1] * z0 / geom.HDIAM)) * chf
        self.chf = grow_assign(self.chf if self.chf.size else np.zeros((0, chf.shape[1])), z, chf[z, :], fill=0.0)
        if m.CBT == E.CBT.ELEVATION:
            cbt = np.asarray(self.Z).reshape(-1, 1) >= m.CBTELEVATION
            cbt = np.tile(cbt, (1, geom.NWALL))
        else:
            cbt = self.HFLUX[:NZ, :] > chf
        self.cbt = grow_assign(self.cbt, z, cbt[z, :], fill=False).astype(bool)

    def MFBT_CALC(self, z):
        fld = self.fluid
        m = self.inputSet.model
        geom = self.inputSet.geometry
        if m.MFBT == E.MFBT.NONE:
            mfbt = np.zeros((z.size, geom.NWALL), dtype=bool)
        else:
            mfbt = self.TWALL(z) > fld.TSAT + m.DTMFB
        self.mfbt = grow_assign(self.mfbt, z, mfbt, fill=False).astype(bool)

    def RHO_CALC(self, z):
        self.VF_CALC(z)
        vf = self.VF(z)
        rho = vf * self.fluid.RHOV(self.vapor.H(z)) + (1 - vf) * self.fluid.RHOL(self.liquid.H(z))
        self._set_cache("rho", z, rho)
        self.UP_CALC(z)
        self.CBT_CALC(z)
        self.MFBT_CALC(z)
        self.RELAXTEVAP_CALC(z)
        self.RELAXTCOND_CALC(z)
        self.NEARWALLTRELAX_CALC(z)

    def UP_CALC(self, z):
        x = self.X(z)
        self._set_cache("up", z, x * self.vapor.U(z) + (1 - x) * self.liquid.U(z))

    def _apply_ktrelax(self, z, t):
        t = np.array(t, dtype=float, copy=True)
        if t.ndim < 2:
            t = t.reshape(-1, 1)
        kt = self.KTRELAX(z)
        sel = (kt > 0).ravel()
        if np.any(sel):
            t[sel, :] = kt[sel]
        return fmax(1e-6, t)

    def RELAXTCOND_CALC(self, z):
        HDIAM = self.inputSet.geometry.HDIAM
        ALPHAL = self.fluid.ALPHAL(self.liquid.H(z))
        Fo = self.FOURIERCOND(z)
        t = HDIAM ** 2 / ALPHAL * Fo
        t = self._apply_ktrelax(z, t)
        self.relaxtcond = grow_assign(self.relaxtcond, z, t)

    def RELAXTEVAP_CALC(self, z):
        HDIAM = self.inputSet.geometry.HDIAM
        ALPHAV = self.fluid.ALPHAV(self.vapor.H(z))
        Fo = self.FOURIEREVAP(z)
        t = HDIAM ** 2 / ALPHAV * Fo
        t = self._apply_ktrelax(z, t)
        self.relaxtevap = grow_assign(self.relaxtevap, z, t)
        return t

    def NEARWALLTRELAX_CALC(self, z):
        m = self.inputSet.model
        if m.NEARWALLRELAX == E.NEARWALLRELAX.QUALITY:
            X = np.atleast_1d(m.NEARWALLRELAXX)
            T = np.atleast_1d(m.NEARWALLRELAXT)[: X.size]
            xeq = self.XEQ(z)
            t = interp1(X, T, xeq, "linear", "extrap")
            t[xeq < X[0]] = T[0]
            t[xeq > X[-1]] = T[-1]
        elif m.NEARWALLRELAX == E.NEARWALLRELAX.VOID:
            d0, n, dvf = m.NEARWALLRELAXCOEF
            ALPHAL = self.fluid.ALPHAL(self.liquid.H(z))
            t = d0 ** 2 / ALPHAL / (self.vapor.VF(z) + dvf) ** n
        else:
            OAFX = self.OAFX(z)
            X = self.XEQ(z)
            G = self.MFLUX(z)
            RHOV = self.fluid.RHOV(self.vapor.H(z))
            RHOL = self.fluid.RHOL(self.liquid.H(z))
            t0, Lx, Lg, Lr, G0 = 0.0541, 0.88, 0.16, 386, 2000
            t = t0 * (1 - Lx * X) * fmin(1, 1 + Lg * (1 - G / G0)) * (1 + Lr * (RHOV / RHOL) ** 2)
            t[self.XEQ(z) <= OAFX] = 0.13
        t = self._apply_ktrelax(z, t)
        self.nearwalltrelax = grow_assign(self.nearwalltrelax, z, t)

    # ------------------------------------------------------------------
    # Transient extraction helper (AbstractField.transient)
    # ------------------------------------------------------------------
    def get_param(self, param):
        parts = param.split(".")
        obj = self
        for p in parts[:-1]:
            obj = obj[p] if isinstance(obj, dict) else getattr(obj, p)
        last = parts[-1]
        if isinstance(obj, dict):
            return obj[last]
        v = getattr(obj, last)
        return v() if callable(v) else v
