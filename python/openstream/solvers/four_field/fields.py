"""Ports of ``+Solvers/+FourField`` Film, Base, Wave and Drop.

The four-field film is the sum of a base film and a disturbance-wave film.
``Film.W``/``Film.U``/``Film.H`` are derived from the two layers.

Handle semantics reproduced from MATLAB: the base and wave layers capture
the mixture handle (``mix``) of the film at construction; copies of a film
(``filmInit``) copy the layers but keep that original mixture handle.
"""

from __future__ import annotations

import numpy as np

from ... import input_enums as E
from ...mlab import idx as _idx
from ..abstract_film import AbstractFilm
from ..base import AbstractField, _linear_rest_assign
from ..three_field.fields import Drop as _Drop3

fmax = np.fmax
fmin = np.fmin


def lin_take(A, z):
    return np.asarray(A).reshape(-1, order="F")[z].reshape(-1, 1)


class Drop(_Drop3):
    """Four-field drop field (identical to the three-field drop)."""


class Film(AbstractFilm):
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
        self.ITR = {}
        self.wave = None
        self.base = None

    def _post_copy(self):
        for name in ("base", "wave"):
            layer = getattr(self, name)
            if layer is not None:
                c = layer.copy()
                c.film = self
                setattr(self, name, c)

    @property
    def W(self):
        return self.base.W + self.wave.W

    @property
    def H(self):
        return self.base.H

    @property
    def U(self):
        W = self.W
        u = W / (self.base.W / self.base.U + self.wave.W / self.wave.U)
        m = W == 0
        u[m] = self.base.U[m]
        return u

    def distributeOAFW(self, Wf, zIdx=None):
        z = self._z(zIdx)
        Wf = np.atleast_2d(np.asarray(Wf, dtype=float))
        model = self.inputSet.model
        if model.OAFFILMSPLIT == E.OAFFILMSPLIT.RATIO:
            eb = model.OAFBASERATIO
        else:
            eb = self.EQUIL(Wf, z)
        if z.size == 1 and Wf.shape[0] != 1:
            raise ValueError("OpenSTREAM:FourFieldSolver:VectorzIdxRequired Film.DISTRIBUTEOAFW: Matrix W cannot be used with scalar zIdx")
        elif z.size != 1 and Wf.shape[0] != z.size:
            if Wf.shape[0] == 1:
                Wf = np.tile(Wf, (z.size, 1))
            else:
                raise ValueError("OpenSTREAM:FourFieldSolver:WandzIdxSizeConstencyRequired Film.DISTRIBUTEOAFW: Matrix W and zIdx size mismatch")
        self.wave.setrows("W", z, (1 - eb) * Wf)
        self.base.setrows("W", z, eb * Wf)
        return eb

    def EQUIL(self, Wf, z=None):
        z = self._z(z)
        perim = self.inputSet.geometry.PERIM
        eqb = self.base.EQTHICK(z)
        # NOTE: base.U(zIdx) uses linear indexing (first wall column)
        Wb = eqb * lin_take(self.base.U, z) * perim * self.base.fluid.RHOF
        return fmin(Wb / Wf, 1)

    def initializeBaseAndWave(self, WIN=None, ITR=None):
        if self.base is None:
            self.base = Base(self)
        if self.wave is None:
            self.wave = Wave(self)
        if WIN is None:
            return
        geom = self.inputSet.geometry
        NW = geom.NWALL
        b, w = self.base, self.wave
        b.setrows("W", 0, WIN * geom.PERIM / np.sum(geom.PERIM))
        b.W = b.W[0:1, :] + np.cumsum(self.MEVAP, axis=0) * geom.PERIM * self.DZ
        b.W = fmax(0, b.W)
        w.W = 0 * b.W
        b.U = self.UALGEBR()
        w.U = b.U.copy()
        self.distributeOAFW(b.W)
        w.U = np.tile(self.mix.vapor.U() * 0.5, (1, NW))
        b.H = np.full((self.NZ, 1), self.fluid.HF)
        w.H = b.H.copy()
        eqf = w.EQFREQUENCY()
        F = np.array(w.FREQUENCY, dtype=float, copy=True)
        if F.shape[0] < self.NZ or F.shape[1] < NW:
            F2 = np.zeros((max(F.shape[0], self.NZ), max(F.shape[1], NW)))
            F2[: F.shape[0], : F.shape[1]] = F
            F = F2
        F[: self.NZ, :NW] = eqf
        oaf = self.mix.OAFIDX()
        F[: oaf + 1, :NW] = np.tile(w.EQFREQUENCY(oaf), (oaf + 1, 1))
        w.FREQUENCY = F
        from ..base import copy_struct
        b.ITR = copy_struct(ITR)
        w.ITR = copy_struct(ITR)

    def copyFlowProperties(self, targets, copyMode="rest"):
        if not isinstance(targets, (list, tuple)):
            targets = [targets]
        for t in targets:
            if np.any(np.asarray(self.Z) != np.asarray(targets[0].Z)):
                raise ValueError("FilmError:copyFlowPropertiesError Source and target objects have mismatched spatial meshes")
            self.base.copyFlowProperties(t.base)
            self.wave.copyFlowProperties(t.wave)


class _Layer(AbstractFilm):
    def __init__(self, film=None):
        super().__init__()
        self.NZ = 0
        self.NTIME = 0
        self.TIME = 0.0
        self.DT = 0.0
        self.TIDX = 1
        self.Z = np.ones((1, 1))
        self.HFLUX = np.ones((1, 1))
        self.W = np.ones((1, 1))
        self.U = np.ones((1, 1))
        self.H = np.full((1, 1), 1e6)
        self.ITR = {}
        self.film = None
        if film is not None:
            self.film = film
            for p in ["NZ", "Z", "DZ", "NTIME", "DT", "TIME", "TIDX", "inputSet", "fluid", "mix"]:
                setattr(self, p, getattr(film, p))
            NW = self.inputSet.geometry.NWALL
            self.W = np.tile(self.W, (film.NZ, NW))
            self.U = np.tile(self.U, (film.NZ, NW))
            self.H = np.tile(self.H, (film.NZ, NW))


class Base(_Layer):

    def copyFlowProperties(self, targets, copyMode="rest", all=False):
        if not isinstance(targets, (list, tuple)):
            targets = [targets]
        for _ in targets:
            t = targets[0]
            if np.any(np.asarray(self.Z) != np.asarray(t.Z)):
                raise ValueError("FilmError:copyFlowPropertiesError Source and target objects have mismatched spatial meshes")
            for name in ("W", "U", "H"):
                if all:
                    setattr(t, name, np.array(getattr(self, name), copy=True))
                else:
                    setattr(t, name, _linear_rest_assign(getattr(t, name), getattr(self, name)))

    def EPSILON(self, z=None):
        z = self._z(z)
        e = self.W[z, :] / self.film.W[z, :]
        e[np.isnan(e)] = 1.0
        return e

    def BETA(self, z=None):
        z = self._z(z)
        return 1 - self.film.wave.BETA(z)

    def BETAP(self, z=None):
        z = self._z(z)
        return self.mix.AFDISTR(0, self.BETA(z), z)

    def ETA(self, z=None):
        z = self._z(z)
        return self.EPSILON(z) * self.BETA(z)

    def MENT(self, z=None):
        z = self._z(z)
        return 0.0 * self.film.MENT(z)

    def MEVAP(self, z=None):
        z = self._z(z)
        return self.BETAP(z) * self.film.MEVAP[z, :]

    def MDEP(self, drop, z=None):
        z = self._z(z)
        return self.ETA(z) * drop.MDEP(z)

    def MTURB(self, z=None):
        z = self._z(z)
        wave = self.film.wave
        Kw = np.asarray(self.inputSet.model.WAVEMIXCOEF, dtype=float).reshape(-1, 1)
        M = fmin(np.abs(self.WL(z)), wave.WL(z)) / Kw / wave.WIDTH(z)
        M = fmin(M, 10)
        return self.mix.AFDISTR(0, M, z)

    def MWAVE(self, drop, z=None, return_net=False):
        z = self._z(z)
        rho = self.fluid.RHOF
        relaxTB = np.asarray(self.inputSet.model.RELAXTB, dtype=float).reshape(-1, 1)
        Mnet = (-self.MEVAP(z) - self.MENT(z) - self.MDEP(drop, z)
                + rho * (self.EQTHICK(z) - self.THICK(z)) / relaxTB)
        Mturb = self.MTURB(z)
        Mwave = fmax(Mnet, 0) + Mturb
        Mwave = self.mix.AFDISTR(0, Mwave, z)
        if return_net:
            return Mwave, Mnet
        return Mwave

    def MTOT(self, drop, z=None):
        z = self._z(z)
        return (self.MEVAP(z) + self.MENT(z) + self.MDEP(drop, z) + self.MWAVE(drop, z)
                - self.film.wave.MBASE(drop, z))

    def FWAVE(self, drop, z=None):
        z = self._z(z)
        if self.inputSet.model.WAVEBASEINT == "VAPORSHEAR":
            return self.film.wave.BETA(z) * self.FVAPOR(z)
        return self.film.wave.BETA(z) * self.FVAPOR(z) + self.film.wave.FDEP(drop, z)

    def FWAVEMASS(self, drop, z=None):
        z = self._z(z)
        # NOTE: MATLAB uses linear indexing U(zIdx) here (first wall column)
        dU = lin_take(self.film.wave.U, z) - lin_take(self.U, z)
        F = self.MWAVE(drop, z) * dU
        return self.mix.AFDISTR(0, F, z)

    def FBASEVAPOR(self, z=None):
        z = self._z(z)
        return self.BETA(z) * self.FVAPOR(z)

    def FDEP(self, drop, z=None):
        z = self._z(z)
        dU = drop.U[z] - self.U[z, :]
        return self.mix.AFDISTR(0, self.MDEP(drop, z) * dU, z)

    def FTOT(self, drop, z=None):
        z = self._z(z)
        if self.inputSet.model.MOMENTBASE == "FULLNOP":
            return (self.FWALL(z) + self.FWAVE(drop, z) + self.FWAVEMASS(drop, z)
                    + self.FBASEVAPOR(z) + self.FDEP(drop, z))
        return (self.FWALL(z) + self.FWAVE(drop, z) + self.FWAVEMASS(drop, z) + self.FBASEVAPOR(z)
                + self.FBUOY(z) + self.FGRAV(z) + self.FDEP(drop, z))

    def EQTHICK(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        D_H = self.inputSet.geometry.HDIAM
        m = model.BASEEQTHICK

        def re_method(coefs):
            Re_v = self.film.mix.vapor.RE(z)
            Re_f = self.film.RE(z)
            return D_H * coefs[0] * Re_v ** coefs[1] * Re_f ** coefs[2]

        if m == "RISO":
            eq = re_method([5.37e-5, -0.64, 1.21])
        elif m == "MFVAL":
            eq = re_method([1.8e-5, -0.5, 1.5])
        elif m == "COEFS":
            eq = re_method(np.asarray(model.BASEEQTHICKCOEF, dtype=float))
        else:
            eq = self.YPLUS2THICK(model.BASEYPLUS, z)
        return fmin(eq, D_H / 2)

    def TBASE(self, z=None):
        z = self._z(z)
        wave = self.film.wave
        lam = wave.SPACING(z)
        dU = wave.U[z, :] - self.U[z, :]
        t = self.BETA(z) * lam / dU
        t[np.isinf(t)] = 0
        return self.mix.AFDISTR(0, t, z)

    def TDRY(self, drop, z=None):
        z = self._z(z)
        per = self.inputSet.geometry.PERIM
        Wb = self.W[z, :]
        Ub = self.U[z, :]
        DM = -self.MEVAP(z) - self.MDEP(drop, z)
        bb = self.BETA(z)
        t = self.TBASE(z) - Wb * bb / per / Ub / DM
        t[DM <= 0] = 0
        return fmax(t, 0)

    def FDRY(self, drop, z=None):
        z = self._z(z)
        tb = self.TBASE(z)
        f = self.TDRY(drop, z) / tb
        f[tb == 0] = 0
        return f

    def WMIN(self, drop, z=None):
        z = self._z(z)
        per = self.inputSet.geometry.PERIM
        Wb = self.W[z, :]
        Ub = self.U[z, :]
        DM = -self.MEVAP(z) - self.MDEP(drop, z)
        bb = self.BETA(z)
        wmin = Wb - per * Ub * DM / bb * self.TBASE(z)
        wmin[bb == 0] = Wb[bb == 0]
        return fmax(wmin, 0)

    def WMINL(self, drop, z=None):
        return self.WMIN(drop, z) / self.inputSet.geometry.PERIM

    def THICKMIN(self, drop, z=None):
        z = self._z(z)
        return self.WMIN(drop, z) / (self.fluid.RHOF * self.U[z, :] * self.inputSet.geometry.PERIM)


class Wave(_Layer):
    flowProperties = ("W", "U", "H", "FREQUENCY")

    def __init__(self, film=None):
        super().__init__(film)
        self.FREQUENCY = np.ones((1, 1))
        if film is not None:
            self.FREQUENCY = np.tile(self.FREQUENCY, (film.NZ, film.inputSet.geometry.NWALL))

    def WL(self, z=None):
        z = self._z(z)
        return self.W[z, :] / self.inputSet.geometry.PERIM

    def THICK(self, z=None):
        z = self._z(z)
        return self.AMPLITUDE(z) * self.BETA(z)

    def BETA(self, z=None):
        z = self._z(z)
        beta = self.WIDTH(z) / self.SPACING(z)
        eps = self.EPSILON(z)
        m = np.isnan(beta)
        beta[m] = eps[m]
        return self.film.mix.AFDISTR(eps, beta, z)

    def EPSILON(self, z=None):
        z = self._z(z)
        e = self.W[z, :] / self.film.W[z, :]
        e[self.W[z, :] <= 0] = 0.0
        return e

    def BETAP(self, z=None):
        z = self._z(z)
        return 1 - self.film.base.BETAP(z)

    def ETA(self, z=None):
        z = self._z(z)
        return 1 - self.film.base.ETA(z)

    def MENT(self, z=None):
        z = self._z(z)
        return self.film.MENT(z) - self.film.base.MENT(z)

    def MEVAP(self, z=None):
        z = self._z(z)
        return self.BETAP(z) * self.film.MEVAP[z, :]

    def MDEP(self, drop, z=None):
        z = self._z(z)
        return self.ETA(z) * drop.MDEP(z)

    def MTURB(self, z=None):
        return self.film.base.MTURB(self._z(z))

    def MBASE(self, drop, z=None):
        z = self._z(z)
        _, Mnet = self.film.base.MWAVE(drop, z, return_net=True)
        M = fmax(-Mnet, 0) + self.MTURB(z)
        return self.mix.AFDISTR(0, M, z)

    def MTOT(self, drop, z=None):
        z = self._z(z)
        return (self.MEVAP(z) + self.MENT(z) + self.MDEP(drop, z) + self.MBASE(drop, z)
                - self.film.base.MWAVE(drop, z))

    def FWALL(self, z=None):
        raise RuntimeError("OpenSTREAM:FourFieldSolver:NoWallShearStress FWALL: Wave does not implement wall shear stress")

    def FBASE(self, drop, z=None):
        return -self.film.base.FWAVE(drop, self._z(z))

    def FBASEMASS(self, drop, z=None):
        z = self._z(z)
        dU = lin_take(self.film.base.U, z) - lin_take(self.U, z)
        return self.mix.AFDISTR(0, self.MBASE(drop, z) * dU, z)

    def FVAPOR(self, z=None):
        z = self._z(z)
        return self.FDRAG(z) + self.FSHEAR(z)

    def FDRAG(self, z=None):
        z = self._z(z)
        dU = self.mix.vapor.U(z) - lin_take(self.U, z)
        F = 0.5 * self.SHAPEFACTOR(z) * self.DRAGCOEF(z) * self.fluid.RHOG * dU ** 2
        F = self.BETA(z) * F
        return self.mix.AFDISTR(0, F, z)

    def FSHEAR(self, z=None):
        z = self._z(z)
        dU = self.mix.vapor.U(z) - lin_take(self.U, z)
        F = 0.5 * self.CV(z) * self.fluid.RHOG * dU ** 2
        return self.BETA(z) * F

    def FDEP(self, drop, z=None):
        z = self._z(z)
        dU = drop.U[z] - self.U[z, :]
        return self.mix.AFDISTR(0, self.MDEP(drop, z) * dU, z)

    def FTOT(self, drop, z=None):
        z = self._z(z)
        return (self.FVAPOR(z) + self.FBUOY(z) + self.FGRAV(z) + self.FDEP(drop, z)
                + self.FBASE(drop, z) + self.FBASEMASS(drop, z))

    def SHAPEFACTOR(self, z=None):
        z = self._z(z)
        c = np.asarray(self.inputSet.model.SHAPEFACTORCOEF, dtype=float)
        re_v = self.film.mix.vapor.RE(z)
        re_w = self.RE(z)
        return (re_w / c[0]) ** c[1] * c[2] * re_v ** c[3]

    def EQSTROUHAL(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        m = model.EQSTROUHAL
        coefs = {"RISO": [1.1236e-4, 0.5, 0.0], "SAWAI": [77.67, -1.3, 0.46], "MFVAL": [4.1e-8, 0.5, 0.5]}.get(m.value)
        if m == "CUSTOM":
            coefs = np.asarray(model.EQSTROUHALCOEF, dtype=float)
        if m in ("RISO", "SAWAI", "MFVAL", "CUSTOM"):
            re_v = self.film.mix.vapor.RE(z)
            re_f = self.film.RE(z)
            return coefs[0] * re_v ** coefs[1] * re_f ** coefs[2]
        geom = self.inputSet.geometry
        eq = np.asarray(model.CSTWAVEFREQ, dtype=float).reshape(-1, 1) * geom.HDIAM / self.film.mix.vapor.U(z)
        return np.tile(eq, (1, geom.NWALL))

    def EQFREQUENCY(self, z=None):
        z = self._z(z)
        return self.EQSTROUHAL(z) * self.film.mix.vapor.U(z) / self.inputSet.geometry.HDIAM

    def EQPERIOD(self, z=None):
        return 1 / self.EQFREQUENCY(z)

    def SPACING(self, z=None):
        z = self._z(z)
        return self.U[z, :] / self.FREQUENCY[z, :]

    def PERIOD(self, z=None):
        z = self._z(z)
        return 1 / self.FREQUENCY[z, :]

    def N(self, z=None):
        return 1 / self.SPACING(z)

    def WIDTH(self, z=None):
        z = self._z(z)
        w = self.AMPLITUDE(z) / self.SHAPEFACTOR(z)
        sp = self.SPACING(z)
        m = np.isnan(w)
        w[m] = sp[m]
        return fmin(w, self.SPACING(z))

    def AMPLITUDE(self, z=None):
        z = self._z(z)
        amp = (self.WL(z) * self.SHAPEFACTOR(z)) / (self.fluid.RHOF * self.FREQUENCY[z, :])
        amp = np.sqrt(np.abs(amp))
        D_H = self.inputSet.geometry.HDIAM
        return fmin(amp, D_H / 2 - self.film.base.THICK(z))

    def DELTAFREQ(self, z=None):
        z = self._z(z)
        relaxTW = np.asarray(self.inputSet.model.RELAXTW, dtype=float).reshape(-1, 1)
        d = (self.EQFREQUENCY(z) - self.FREQUENCY[z, :]) / self.U[z, :] / relaxTW
        return self.mix.AFDISTR(0, d, z)

    def REV(self, z=None):
        z = self._z(z)
        c = np.asarray(self.inputSet.model.WAVEDRAGCOEF, dtype=float)
        du = self.film.mix.vapor.U(z) - self.U[z, :]
        return self.fluid.RHOG * du * c[0] / self.fluid.MUG

    def DRAGCOEF(self, z=None):
        z = self._z(z)
        c = np.asarray(self.inputSet.model.WAVEDRAGCOEF, dtype=float)
        return (c[1] / self.REV(z)) ** 2 + c[2]
