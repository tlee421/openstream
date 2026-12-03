"""Ports of ``+Solvers/+Mixture/Liquid.m`` and ``Vapor.m``."""

from __future__ import annotations

import numpy as np

from ...mlab import idx as _idx

fmax = np.fmax
fmin = np.fmin


def sum2(a):
    return np.sum(a, axis=1, keepdims=True)


class _Phase:
    def __init__(self, mix):
        self.mix = mix
        self.NZ = mix.NZ  # captured at construction (as in MATLAB)

    def _z(self, z):
        return _idx(z, self.NZ)

    def TIME(self):
        return self.mix.TIME

    def Z(self, z=None):
        return np.asarray(self.mix.Z).reshape(-1, 1)[self._z(z)]


class Liquid(_Phase):

    def X(self, z=None):
        z = self._z(z)
        return 1 - self.mix.X(z)

    def VF(self, z=None):
        z = self._z(z)
        return 1 - self.mix.VF(z)

    def C(self, z=None):
        z = self._z(z)
        return self.VF(z) * self.mix.fluid.RHOL(self.H(z)) / self.mix.RHO(z)

    def W(self, z=None):
        z = self._z(z)
        return self.X(z) * self.mix.W[z]

    def Q(self, z=None):
        z = self._z(z)
        return self.W(z) / self.mix.fluid.RHOL(self.H(z))

    def U(self, z=None):
        z = self._z(z)
        VF = self.VF(z)
        u = self.MFLUX(z) / VF / self.mix.fluid.RHOL(self.H(z))
        mixU = self.mix.U(z)
        X = self.mix.X(z)
        sp = np.isnan(u) | (1 - X < 1e-2)
        u = np.array(u, copy=True)
        u[sp] = mixU[sp]
        return u

    def H(self, z=None):
        z = self._z(z)
        X = self.mix.X(z)
        h = (self.mix.H[z] - X * self.mix.vapor.H(z)) / (1 - X)
        fluid = self.mix.fluid
        h = fmin(h, fluid.HF)
        sp = np.isnan(h) | (1 - X < 1e-2)
        h[sp] = fluid.HF
        return h

    def MFLUX(self, z=None):
        z = self._z(z)
        return self.W(z) / self.mix.inputSet.geometry.AREA

    def RE(self, z=None):
        z = self._z(z)
        geom = self.mix.inputSet.geometry
        return 4 * self.W(z) / self.mix.fluid.MUL(self.H(z)) / np.sum(geom.PERIM)

    def HFLUX(self, z=None):
        z = self._z(z)
        return self.mix.HFLUX[z, :] - self.mix.vapor.HFLUX(z) - self.mix.vapor.HFLUXWALEVAP(z)

    def T(self, z=None):
        z = self._z(z)
        return self.mix.fluid.T(self.H(z))

    def NU(self, twall, z=None):
        z = self._z(z)
        model = self.mix.inputSet.model
        geom = self.mix.inputSet.geometry
        fluid = self.mix.fluid
        Re = self.RE(z)
        Pr = fluid.PRANDTLL(self.H(z))
        s = model.SPHTM
        if s == "DITTUSBOELTER":
            nu = 0.023 * Re ** 0.8 * Pr ** 0.4
            nu = np.tile(nu, (1, geom.NWALL))
        elif s == "DITTUSBOELTERGEN":
            c = model.DITTUSBOELTERCOEF
            nu = c[0] * Re ** c[1] * Pr ** c[2]
            nu = np.tile(nu, (1, geom.NWALL))
        elif s == "SIEDERTATE":
            nu = 0.027 * Re ** 0.8 * Pr ** (1 / 3)
            mub = np.tile(fluid.MUL(self.H(z)), (1, geom.NWALL))
            Hwall = fluid.coolpropH.enthalpy("P", fluid.PRESSURE, "T", fmin(fluid.TSAT, twall) - 1e-6)
            muw = fluid.MUL(Hwall).reshape(-1, geom.NWALL, order="F")
            nu = nu * (mub / muw) ** 0.14
        elif s == "GNIELINSKI":
            f = self.mix.FWL(z)
            nu = (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * (f / 8) ** 0.5 * (Pr ** (2 / 3) - 1))
            nu = np.tile(nu, (1, geom.NWALL))
        return nu

    def HWALL(self, twall, z=None):
        z = self._z(z)
        geom = self.mix.inputSet.geometry
        k = self.mix.fluid.KL(self.H(z))
        return self.NU(twall, z) * k / geom.HDIAM


class Vapor(_Phase):

    def X(self, z=None):
        z = self._z(z)
        return self.mix.X(z)

    def VF(self, z=None):
        z = self._z(z)
        return self.mix.VF(z)

    def C(self, z=None):
        z = self._z(z)
        return self.VF(z) * self.mix.fluid.RHOV(self.H(z)) / self.mix.RHO(z)

    def W(self, z=None):
        z = self._z(z)
        return self.X(z) * self.mix.W[z]

    def Q(self, z=None):
        z = self._z(z)
        return self.W(z) / self.mix.fluid.RHOV(self.H(z))

    def U(self, z=None):
        z = self._z(z)
        u = self.MFLUX(z) / self.VF(z) / self.mix.fluid.RHOV(self.H(z))
        mixU = self.mix.U(z)
        sp = np.isnan(u)
        u = np.array(u, copy=True)
        u[sp] = mixU[sp]
        return u

    def H(self, z=None):
        z = self._z(z)
        model = self.mix.inputSet.model
        if model.THERMALNONEQ == "MRM":
            WV = self.mix.MRM["WV"][z, :]
            h = sum2(self.mix.MRM["HV"][z, :] * WV) / sum2(WV)
            h[np.isnan(h)] = self.mix.fluid.HG
        else:
            X = fmin(self.mix.X(z), self.mix.XEQ(z))
            h = (self.mix.H[z] - (1 - X) * self.mix.fluid.HF) / X
            h[np.isnan(h) | np.isinf(h)] = self.mix.fluid.HG
        return h

    def MFLUX(self, z=None):
        z = self._z(z)
        return self.W(z) / self.mix.inputSet.geometry.AREA

    def RE(self, z=None):
        z = self._z(z)
        geom = self.mix.inputSet.geometry
        fluid = self.mix.fluid
        H = self.H(z)
        return fluid.RHOV(H) * self.U(z) * geom.HDIAM / fluid.MUV(H)

    def FW(self, z=None):
        z = self._z(z)
        model = self.mix.inputSet.model
        if model.SPMTM == "BLASIUS":
            return model.FRICTION[0] * self.RE(z) ** model.FRICTION[1] + model.FRICTION[2]

    def TAUW(self, z=None):
        z = self._z(z)
        geom = self.mix.inputSet.geometry
        f = self.FW(z)
        RHO = self.mix.fluid.RHOV(self.H(z))
        U = self.U(z)
        tauw = 0.5 * (f / 4) * RHO * U ** 2
        return np.tile(tauw, (1, geom.NWALL))

    def HFLUXWALEVAP(self, z=None):
        z = self._z(z)
        return self.mix.WALEVAPRATIO(z) * self.mix.HFLUX[z, :]

    def HFLUX(self, z=None):
        z = self._z(z)
        geom = self.mix.inputSet.geometry
        return self.mix.HWALHEAT(z) / geom.PERIM

    def T(self, z=None):
        z = self._z(z)
        return self.mix.fluid.T(self.H(z))

    def NU(self, twall=None, z=None):
        z = self._z(z)
        model = self.mix.inputSet.model
        geom = self.mix.inputSet.geometry
        fluid = self.mix.fluid
        Re = self.RE(z)
        Pr = fluid.PRANDTLV(self.H(z))
        s = model.SPHTM
        if s == "DITTUSBOELTER":
            nu = 0.023 * Re ** 0.8 * Pr ** 0.4
            nu = np.tile(nu, (1, geom.NWALL))
        elif s == "DITTUSBOELTERGEN":
            c = model.DITTUSBOELTERCOEF
            nu = c[0] * Re ** c[1] * Pr ** c[2]
            nu = np.tile(nu, (1, geom.NWALL))
        elif s == "SIEDERTATE":
            nu = 0.027 * Re ** 0.8 * Pr ** (1 / 3)
            mub = np.tile(fluid.MUV(self.H(z)), (1, geom.NWALL))
            Hwall = fluid.coolpropH.enthalpy("P", fluid.PRESSURE, "T", fmax(fluid.TSAT, twall) + 1e-6)
            muw = fluid.MUV(Hwall).reshape(-1, geom.NWALL, order="F")
            nu = nu * (mub / muw) ** 0.14
        elif s == "GNIELINSKI":
            f = self.FW(z)
            nu = (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * (f / 8) ** 0.5 * (Pr ** (2 / 3) - 1))
            nu = np.tile(nu, (1, geom.NWALL))
        return nu

    def HWALL(self, twall, z=None):
        z = self._z(z)
        geom = self.mix.inputSet.geometry
        k = self.mix.fluid.KV(self.H(z))
        return self.NU(twall, z) * k / geom.HDIAM
