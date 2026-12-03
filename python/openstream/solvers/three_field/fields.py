"""Ports of ``+Solvers/+ThreeField/Film.m`` and ``Drop.m``."""

from __future__ import annotations

import math

import numpy as np

from ... import input_enums as E
from ...mlab import grow_assign, idx as _idx
from ..abstract_film import AbstractFilm, _maxall
from ..base import AbstractField

fmax = np.fmax
fmin = np.fmin


def sum2(a):
    return np.sum(a, axis=1, keepdims=True)


def discretize(x, edges):
    """MATLAB ``discretize`` (1-based bin indices, NaN outside)."""
    x = np.asarray(x, dtype=float).ravel()
    edges = np.asarray(edges, dtype=float).ravel()
    out = np.full(x.shape, np.nan)
    for i, v in enumerate(x):
        for b in range(edges.size - 1):
            last = b == edges.size - 2
            if edges[b] <= v < edges[b + 1] or (last and v == edges[b + 1]):
                out[i] = b + 1
                break
    return out


class Film(AbstractFilm):
    """Three-field liquid film. W, U: (NZ, NWALL); H: (NZ, 1)."""

    def __init__(self, inputSet=None, fluid=None):
        super().__init__(inputSet, fluid)
        self.NZ = 0
        self.NTIME = 0
        self.TIME = 0.0
        self.DT = 0.0
        self.TIDX = 1
        self.Z = np.ones((1, 1))
        self.HFLUX = np.ones((1, 1))
        self.MEVAP = -np.ones((1, 1))
        self.W = np.ones((1, 1))
        self.U = np.ones((1, 1))
        self.H = np.full((1, 1), 1e6)
        self.ITR = {}


class Drop(AbstractField):
    """Three-field entrained-droplet field. W, U, H: (NZ, 1)."""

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

    def setrows(self, name, z, val):
        setattr(self, name, grow_assign(np.atleast_2d(getattr(self, name)), np.atleast_1d(z), val))

    def CONC(self, z=None):
        z = self._z(z)
        vapor = self.mix.vapor
        rhof, rhog = self.fluid.RHOF, self.fluid.RHOG
        Wd = self.W[z]
        neg = Wd < 0
        Wd = np.abs(Wd)
        conc = Wd / (Wd / rhof + vapor.W(z) / rhog)
        conc[neg] = -conc[neg]
        return conc

    def KENH(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        kdist = self.mix.KDIST(z)
        if model.DEPENHANCEMENT == E.DEPENHANCEMENT.NONE:
            return np.ones((z.size, 1))
        B, D = 7.898, 4.791
        zRef = [0.05, 0.15, 0.45]
        Zc = np.asarray(self.Z).ravel()
        edges = np.concatenate([[0.0], np.atleast_1d(model.KLOC), [Zc[-1]]])
        bins = discretize(Zc[z], edges).astype(int) - 1
        BR = np.concatenate([[0.0], np.atleast_1d(model.KBLOCKRATIO)])[bins].reshape(-1, 1)
        kenhmax = 0.95 * (D * BR + 1) * (B * BR + 1)

        def kfunc(zz, km):
            return (((km - 1) * zz / zRef[0] + 1) * (zz <= zRef[0])
                    + km * ((zz > zRef[0]) & (zz <= zRef[1]))
                    + 1 / ((1 - 1 / km) * (zz - zRef[1]) / (zRef[2] - zRef[1]) + 1 / km) * ((zz > zRef[1]) & (zz <= zRef[2]))
                    + 1 * (zz > zRef[2]))

        kenh = kfunc(kdist, kenhmax)
        KG = np.concatenate([[0.0], np.atleast_1d(model.KTUNING)])[bins].reshape(-1, 1)
        return KG * (kenh - 1) + 1

    def MDEP(self, z=None, enhanced=True):
        z = self._z(z)
        model = self.inputSet.model
        rhog = self.fluid.RHOG
        sig = self.fluid.SIGMA
        hdiam = self.inputSet.geometry.HDIAM
        conc = np.abs(self.CONC(z)) + 1e-6
        neg = (self.W[z] < 0)
        if model.DEPOSITION == E.DEPOSITION.NONE:
            mdep = np.zeros((z.size, 1))
        elif model.DEPOSITION == E.DEPOSITION.GOVAN:
            if np.all(conc / rhog < 0.3):
                mdep = 0.18 * conc / math.sqrt(rhog * hdiam / sig)
            else:
                mdep = 0.083 * (conc / rhog) ** (-0.65) * conc / math.sqrt(rhog * hdiam / sig)
        else:
            kd = 0.0632 * (conc / rhog) ** -0.5 * math.sqrt(sig / (rhog * hdiam))
            mdep = kd * conc
        mdep = np.array(mdep, copy=True)
        mdep[neg] = -mdep[neg]
        if enhanced:
            mdep = self.KENH(z) * mdep
        return self.mix.AFDISTR(0, mdep, z)

    def MU(self, z=None):
        z = self._z(z)
        return self.fluid.MUL(self.H[z])

    def RE(self, z=None):
        z = self._z(z)
        return 4 * self.W[z] / self.MU(z) / np.sum(self.inputSet.geometry.PERIM)

    def VR(self, z=None):
        z = self._z(z)
        return self.mix.vapor.U(z) - self.U[z]

    def REV(self, z=None):
        z = self._z(z)
        RHOV = self.fluid.RHOV(self.H[z])
        MUV = self.fluid.MUV(self.H[z])
        return RHOV * np.abs(self.VR(z)) * self.DIAM(z) / MUV

    def DIAM(self, z=None):
        z = self._z(z)
        return np.full((z.size, 1), self.inputSet.model.DROPDIAM)

    def AREA(self, z=None):
        z = self._z(z)
        return math.pi * self.DIAM(z) ** 2

    def VOLUME(self, z=None):
        z = self._z(z)
        return (math.pi / 6) * self.DIAM(z) ** 3

    def DENSITY(self, z=None):
        z = self._z(z)
        area = self.inputSet.geometry.AREA
        return self.W[z] / self.U[z] / self.VOLUME(z) / self.fluid.RHOF / area

    def AI(self, z=None):
        z = self._z(z)
        return self.DENSITY(z) * self.AREA(z)

    def DRAG(self, z=None):
        z = self._z(z)
        Re = np.array(self.REV(z), copy=True)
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
            raise NotImplementedError("DROPDRAG DISTORDED references undefined variables in MATLAB as well")
        return fmin(cd, 1)

    def FBUOY(self, z=None):
        z = self._z(z)
        DPDZ = self.mix.DP["Tot"][z] / self.DZ
        return self.mix.AFDISTR(0, DPDZ, z)

    def FGRAV(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        model = self.inputSet.model
        Fg = -model.G * math.cos(geom.ANGLE * math.pi / 180) * self.fluid.RHOF
        return self.mix.AFDISTR(0, Fg, z)

    def FDRAG(self, z=None):
        z = self._z(z)
        UVAP = self.mix.vapor.U(z)
        rhog = self.fluid.RHOG
        dU = UVAP - self.U[z]
        tau = np.sign(dU) * 0.5 * self.DRAG(z) * rhog * np.abs(dU) ** 2
        Fd = self.AREA(z) / self.VOLUME(z) * tau
        return self.mix.AFDISTR(0, Fd, z)

    def FENT(self, film, z=None):
        z = self._z(z)
        perim = self.inputSet.geometry.PERIM
        ent = -film.MENT(z)
        rhof = self.fluid.RHOF
        Fe = sum2(perim * (film.rows("U", z) - self.U[z]) * ent) * rhof * self.U[z] / self.W[z]
        return self.mix.AFDISTR(0, Fe, z)

    def FTOT(self, film, z=None, opt=0):
        z = self._z(z)
        if opt == 1:
            return self.FDRAG(z) + self.FBUOY(z) + self.FGRAV(z)
        return self.FDRAG(z) + self.FBUOY(z) + self.FGRAV(z) + self.FENT(film, z)

    def USLIP(self, z=None):
        z = self._z(z)
        u = self.inputSet.model.DROPSLIP * self.mix.vapor.U(z)
        return self.mix.AFDISTR(self.mix.liquid.U(z), u, z)

    def UALGEBR(self, film, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        Ad = self.mix.liquid.VF(z) * geom.AREA - sum2(geom.PERIM * film.THICK(z))
        u = self.W[z] / self.fluid.RHOF / Ad
        return self.mix.AFDISTR(self.mix.liquid.U(z), u, z)

    def UEQUIL(self, film, z=None, opt=0):
        z = self._z(z)
        options = self.inputSet.options
        it_U = [self.U[z].copy()]
        it_F = [self.FTOT(film, z, opt)]
        it_U.append(it_U[0] + 0.1)
        self.setrows("U", z, it_U[1])
        it_F.append(self.FTOT(film, z, opt))
        eps = 1.0
        err = np.nan
        k = 1
        for k in range(2, int(options.UDEQUILMAXITER)):
            Uiter = it_U[k - 2] - it_F[k - 2] * (it_U[k - 1] - it_U[k - 2]) / (it_F[k - 1] - it_F[k - 2])
            it_U.append((1 - eps) * it_U[k - 1] + eps * Uiter)
            self.setrows("U", z, it_U[k])
            it_F.append(self.FTOT(film, z, opt))
            err = _maxall(np.abs(it_F[k]))
            if err < options.UDEQUILTOL:
                break
        if err > options.UDEQUILTOL:
            # MATLAB calls drop.log (not defined on Drop); report on stdout instead
            print(f"\nEquilibrium drop velocity not converged at node {z + 1} after {k + 1} iterations. "
                  f"\nVolumetric force residual = {err:g} N/m^3.\n")
        return self.mix.AFDISTR(self.mix.liquid.U(z), self.U[z], z)

    def X(self, z=None):
        z = self._z(z)
        return 1 - self.W[z] / self.mix.NEARWALL["WBULK"][z]
