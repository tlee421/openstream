"""Port of ``+Solvers/AbstractFilm.m`` (shared by the three- and four-field films)."""

from __future__ import annotations

import math

import numpy as np

from .. import input_enums as E
from ..mlab import grow_assign, idx as _idx
from .base import AbstractField

fmax = np.fmax
fmin = np.fmin


def sum2(a):
    return np.sum(a, axis=1, keepdims=True)


def _maxall(a):
    a = np.asarray(a, dtype=float)
    if a.size == 0 or np.all(np.isnan(a)):
        return np.nan
    return float(np.nanmax(a))


class AbstractFilm(AbstractField):
    """Film field base class. Arrays: W, U (NZ, NWALL); H (NZ, 1)."""

    flowProperties = ("W", "U", "H", "ITR")

    def __init__(self, inputSet=None, fluid=None):
        self.DZ = 0.0
        self.inputSet = inputSet
        self.fluid = fluid
        self.mix = None

    def _z(self, z):
        return _idx(z, self.NZ)

    def setrows(self, name, z, val):
        """MATLAB ``obj.(name)(zIdx,:) = val`` (with growth)."""
        setattr(self, name, grow_assign(np.atleast_2d(getattr(self, name)), np.atleast_1d(z), val))

    def rows(self, name, z):
        return np.atleast_2d(getattr(self, name))[z, :]

    # ------------------------------------------------------------------
    def WL(self, z=None):
        z = self._z(z)
        return self.rows("W", z) / self.inputSet.geometry.PERIM

    def THICK(self, z=None):
        z = self._z(z)
        return self.WL(z) / self.rows("U", z) / self.fluid.RHOF

    def THICKHH(self, z=None):
        z = self._z(z)
        RE = fmax(self.RE(z), 1e-6)
        tau_i = np.abs(self.FWALL(z))
        tau_w = np.abs(self.FVAPOR(z))
        rhof = self.fluid.RHOF
        nu_f = self.fluid.MUF / rhof
        tau_c = (1 / 3) * tau_i + (2 / 3) * tau_w
        u_l_star = np.sqrt(tau_c / rhof)
        delta_plus = ((0.707 * RE ** 0.5) ** 2.5 + (0.037 * RE ** 0.9) ** 2.5) ** 0.4
        return delta_plus * nu_f / u_l_star

    def RE(self, z=None):
        z = self._z(z)
        return np.abs(4 * self.WL(z) / self.fluid.MUF)

    def MENT(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        Wf = self.rows("W", z)
        negfilm = np.flatnonzero((Wf < 0).reshape(-1, order="F"))
        Wf = np.abs(Wf)
        ent = model.ENTRAINMENT
        if ent == E.ENTRAINMENT.NONE:
            ment = np.zeros((z.size, 1))
        elif ent == E.ENTRAINMENT.GOVAN:
            vapor = self.mix.vapor
            rhof, rhog = self.fluid.RHOF, self.fluid.RHOG
            muf, mug = self.fluid.MUF, self.fluid.MUG
            sig = self.fluid.SIGMA
            geom = self.inputSet.geometry
            hdiam, area, perim = geom.HDIAM, geom.AREA, geom.PERIM
            k, n1, n2 = 5.75e-5, 0.316, 0.632
            Wfc = muf * math.exp(5.8504 + 0.4249 * mug / muf * math.sqrt(rhof / rhog)) * perim / 4
            ment = (k * ((Wf / perim - Wfc / perim) ** 2 * 16 / (rhof * sig * hdiam)) ** n1
                    * (rhof / rhog) ** n2 * vapor.W(z) / area)
            ment = np.array(ment, copy=True)
            ment[Wf <= Wfc] = 0
        else:
            coefs = {
                E.ENTRAINMENT.OKAWA2003: [320, 0.111, 4.79e-4, 1],
                E.ENTRAINMENT.OKAWA2004: [320, 0, 0.0310, 2.3, 0.0675, 1.2, 0.2950, 0.5],
                E.ENTRAINMENT.OKAWA2004MOD: [320, 0, 0.0310, 2.3, 0.0675, 1.2],
                E.ENTRAINMENT.OKAWAMFVAL: [320, 0, 0.0310, 2.3, 0.0387, 0.39],
                E.ENTRAINMENT.OKAWACT: [320, 0, 0.0310, 2.3, 0.0386, 0.908],
                E.ENTRAINMENT.OKAWARD: [320, 0, 0.0310, 2.3, 0.0319, 0.8496],
            }.get(ent)
            if coefs is None:
                coefs = list(np.atleast_1d(model.OKAWACOEFS))
            ment = self.OKAWAMENT(z, np.asarray(coefs, dtype=float))
        ment = np.array(ment, dtype=float, copy=True)
        if negfilm.size:
            mf = ment.reshape(-1, order="F")
            mf[negfilm] = -mf[negfilm]
            ment = mf.reshape(ment.shape, order="F")
        return -self.mix.AFDISTR(0, ment, z)

    def MEXCH(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        n_wall = geom.NWALL
        exch = geom.FILMEXCHANGES()
        data = self.CROSSFLOWW(z)
        Mexch = np.zeros((z.size, n_wall))
        for w in range(n_wall):
            partners = data[w]["partners"]
            net = np.sum(data[w]["crossFlows_in"], axis=1)
            for p in partners:
                selfIdx = data[p]["partners"].index(w)
                net = net - data[p]["crossFlows_in"][:, selfIdx]
            Mexch[:, w] = net / exch[w]["perimeter"]
        return Mexch

    def CROSSFLOWW(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        geom = self.inputSet.geometry
        exch = geom.FILMEXCHANGES()
        out = []
        if model.FILMCROSSFLOW == E.FILMCROSSFLOW.NONE:
            for w in range(geom.NWALL):
                partners = list(exch[w]["partners"])
                out.append({"wallIdx": w, "partners": partners, "crossFlows_in": np.zeros((z.size, len(partners)))})
        else:
            thick = np.abs(self.THICK(z))
            C = 0.5
            for w in range(geom.NWALL):
                partners = list(exch[w]["partners"])
                tw = thick[:, w]
                cin = np.zeros((z.size, len(partners)))
                for k, p in enumerate(partners):
                    cin[:, k] = fmax(C * (thick[:, p] - tw), 0)
                out.append({"wallIdx": w, "partners": partners, "crossFlows_in": cin})
        return out

    def MTOT(self, drop, z=None):
        z = self._z(z)
        return self.rows("MEVAP", z) + self.MENT(z) + drop.MDEP(z) + self.MEXCH(z)

    def CW(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        C = 0.005
        Re_t = model.RETRANSITION
        f_w_lam = model.FWLAM
        RE = fmax(self.RE(z), 1e-6)
        fr = model.THINFILMFRIC
        if fr == E.THINFILMFRIC.TURBULENT:
            Cw = self.CW_TURB_CALC(z, C)
        elif fr == E.THINFILMFRIC.LAMINAR:
            Cw = self.CW_LAM_CALC(z, C)
        elif fr == E.THINFILMFRIC.TRANSITION:
            if np.all(RE < Re_t) and RE.size:
                Cw = f_w_lam / RE
            else:
                Cw = (3.6 * np.log10(6.9 / RE)) ** (-2)
        elif fr == E.THINFILMFRIC.TRACE:
            f_lam = f_w_lam / RE
            f_turb = (3.6 * np.log10(6.9 / RE)) ** (-2)
            mask = RE > 100
            Cw = np.array(f_lam, copy=True)
            Cw[mask] = (f_lam[mask] ** 3 + f_turb[mask] ** 3) ** (1 / 3)
        return self.mix.AFDISTR(C, Cw, z)

    def FWALL(self, z=None):
        z = self._z(z)
        return -0.5 * self.CW(z) * self.fluid.RHOF * self.rows("U", z) ** 2

    def UWALL(self, z=None):
        z = self._z(z)
        return (-self.FWALL(z) / self.fluid.RHOF) ** 0.5

    def YPLUS2THICK(self, yplus, z=None):
        z = self._z(z)
        nu = self.fluid.MUF / self.fluid.RHOF
        return yplus / self.UWALL(z) * nu

    def YPLUSTHICKTAUW(self, yplus, z=None):
        z = self._z(z)
        rho = self.fluid.RHOF
        nu = self.fluid.MUF / rho
        tau_w = np.abs(self.FWALL(z))
        u_star = (tau_w / rho) ** 0.5
        return yplus / u_star * nu

    def CV(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        nwall = self.inputSet.geometry.NWALL
        Re_vap = self.mix.vapor.RE(z)
        C = (3.6 * np.log10(6.9 / Re_vap)) ** (-2)
        vf_model = model.VAPORFRIC
        if vf_model == E.VAPORFRIC.CONSTANT:
            # MATLAB: repmat(C, length(zIdx), nwall) with C (k,1)
            Cv = np.tile(C, (z.size, nwall))
        elif vf_model == E.VAPORFRIC.WALLIS:
            vf = self.mix.vapor.VF(z)
            Cv = C * (1 + 75 * (1 - vf))
            Cv = np.tile(Cv, (1, nwall))
        elif vf_model == E.VAPORFRIC.WALLISTHICK:
            thick = np.abs(self.THICK(z))
            Cv = self.CV_WALLISTHICK_CALC(thick, C)
        elif vf_model == E.VAPORFRIC.SMOOTH:
            Re_vap = self.mix.vapor.RE(z)
            Cv = (3.6 * np.log10(6.9 / Re_vap)) ** (-2)
        return self.mix.AFDISTR(0, Cv, z)

    def FVAPOR(self, z=None):
        z = self._z(z)
        UVAP = self.mix.vapor.U(z)
        return 0.5 * self.CV(z) * self.fluid.RHOG * (UVAP - self.rows("U", z)) ** 2

    def FBUOY(self, z=None):
        z = self._z(z)
        thick = np.abs(self.THICK(z))
        DPDZ = self.mix.DP["Tot"][z] / self.DZ
        return self.mix.AFDISTR(0, thick * DPDZ, z)

    def FGRAV(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        model = self.inputSet.model
        thick = np.abs(self.THICK(z))
        Fg = -thick * (model.G * math.cos(geom.ANGLE * math.pi / 180) * self.fluid.RHOF)
        return self.mix.AFDISTR(0, Fg, z)

    def FDEP(self, drop, z=None):
        z = self._z(z)
        dep = drop.MDEP(z)
        Fdep = (drop.U[z] - self.rows("U", z)) * dep
        return self.mix.AFDISTR(0, Fdep, z)

    def FEXCH(self, z=None):
        z = self._z(z)
        geom = self.inputSet.geometry
        exch = geom.FILMEXCHANGES()
        data = self.CROSSFLOWW(z)
        uf = self.rows("U", z)
        F = np.zeros((z.size, geom.NWALL))
        for w in range(geom.NWALL):
            Pn = exch[w]["perimeter"]
            thrust = np.zeros(z.size)
            for k, p in enumerate(data[w]["partners"]):
                dU = uf[:, p] - uf[:, w]
                thrust = thrust + (data[w]["crossFlows_in"][:, k] / Pn) * dU
            F[:, w] = thrust
        return F

    def FTOT(self, drop, z=None):
        z = self._z(z)
        return (self.FWALL(z) + self.FVAPOR(z) + self.FBUOY(z) + self.FGRAV(z)
                + self.FDEP(drop, z) + self.FEXCH(z))

    def Fff(self, z=None):
        z = self._z(z)
        return self.FWALL(z) - self.FGRAV(z)

    def UALGEBR(self, z=None):
        z = self._z(z)
        TAUW = self.mix.TAUW(z)
        Cw = self.CW(z)
        U = np.sqrt((2 * TAUW / self.fluid.RHOF) / Cw)
        return self.mix.AFDISTR(self.mix.liquid.U(z), U, z)

    def _secant_equil(self, z, force, maxiter, tol, label):
        it_U = [self.rows("U", z).copy()]
        it_F = [force()]
        it_U.append(it_U[0] + 0.1)
        self.setrows("U", z, it_U[1])
        it_F.append(force())
        eps = 1.0
        err = np.nan
        for k in range(2, int(maxiter)):
            Uiter = it_U[k - 2] - it_F[k - 2] * (it_U[k - 1] - it_U[k - 2]) / (it_F[k - 1] - it_F[k - 2])
            it_U.append((1 - eps) * it_U[k - 1] + eps * Uiter)
            self.setrows("U", z, it_U[k])
            it_F.append(force())
            err = _maxall(np.abs(it_F[k]))
            if err < tol:
                break
        if err > tol:
            print(f"{type(self).__module__}.{type(self).__name__} {label} model : not converged -> err={err:0.4f}")
        return self.mix.AFDISTR(self.mix.liquid.U(z), self.rows("U", z), z)

    def UEQUILS(self, z=None):
        z = self._z(z)
        opt = self.inputSet.options
        return self._secant_equil(z, lambda: self.FVAPOR(z) + self.FWALL(z), opt.UFEQUILMAXITER,
                                  opt.UFEQUILTOL, "UEQUILS")

    def UEQUIL(self, drop, z=None):
        z = self._z(z)
        opt = self.inputSet.options
        return self._secant_equil(z, lambda: self.FTOT(drop, z), opt.UFEQUILMAXITER, opt.UFEQUILTOL, "UEQUIL")

    def X(self, z=None):
        z = self._z(z)
        return 1 - self.rows("W", z) / self.mix.NEARWALL["W"][z, :]

    def STABLETHICK(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        if model.MINSTABLETHICK == E.MINSTABLETHICK.CHUN:
            hflux = self.rows("HFLUX", z)
            hfg = self.fluid.HFG
            v_f = 1 / self.fluid.RHOF
            v_g = 1 / self.fluid.RHOG
            v_fg = v_g - v_f
            mu_f = self.fluid.MUF
            mu_g = self.fluid.MUG
            sigma = self.fluid.SIGMA
            G = self.mix.liquid.MFLUX(z)
            return (hflux / (hfg * G)) ** 0.35 * v_fg * mu_f ** 2 / sigma * 10 ** (8.8 * (mu_g / mu_f) ** 0.617)

    def HTC(self, z=None):
        z = self._z(z)
        model = self.inputSet.model
        nwall = self.inputSet.geometry.NWALL
        k_film = self.fluid.KF
        k_vapor = self.fluid.KG
        nu_vap = self.mix.vapor.NU()
        D_h = self.inputSet.geometry.HDIAM
        baseThick = self.YPLUSTHICKTAUW(model.BASEYPLUS, z)
        thick = self.THICK(z)
        minstable = self.STABLETHICK(z)
        nu_vap_wall = np.tile(nu_vap, (1, nwall)) if nu_vap.shape[1] == 1 else nu_vap
        htc = np.zeros((z.size, nwall))
        mask_dry = (thick < minstable) | (thick == 0)
        mask_base = ~mask_dry & (baseThick <= thick)
        mask_thin = ~mask_dry & (thick < baseThick)
        htc[mask_dry] = _mask_vals(nu_vap_wall, mask_dry) * (k_vapor / D_h)
        htc[mask_base] = k_film / baseThick[mask_base]
        htc[mask_thin] = k_film / thick[mask_thin]
        return htc

    def HTCWAKE(self, dry, z=None):
        z = self._z(z)
        model = self.inputSet.model
        nwall = self.inputSet.geometry.NWALL
        k_film = self.fluid.KF
        k_vapor = self.fluid.KG
        nu_vap = self.mix.vapor.NU()
        D_h = self.inputSet.geometry.HDIAM
        baseThick = self.YPLUSTHICKTAUW(model.BASEYPLUS, z)
        thick = self.THICK(z)
        nu_vap_wall = np.tile(nu_vap, (1, nwall)) if nu_vap.shape[1] == 1 else nu_vap
        htc = np.zeros((z.size, nwall))
        mask_dry = np.asarray(dry, dtype=bool)
        mask_base = ~mask_dry & (baseThick <= thick)
        mask_thin = ~mask_dry & (thick < baseThick)
        htc[mask_dry] = _mask_vals(nu_vap_wall, mask_dry) * (k_vapor / D_h)
        htc[mask_base] = k_film / baseThick[mask_base]
        htc[mask_thin] = k_film / thick[mask_thin]
        return htc

    # --- private helpers ----------------------------------------------
    def CW_TURB_CALC(self, z, C):
        return np.full((z.size, self.inputSet.geometry.NWALL), C)

    def CW_LAM_CALC(self, z, C):
        RE = fmax(self.RE(z), 1e-6)
        return fmax(16 / RE, C)

    def CV_WALLISTHICK_CALC(self, thick, C):
        geom = self.inputSet.geometry
        return C * (1 + (75 / geom.AREA) * sum2(geom.PERIM * thick))

    def ENTNUM(self, z):
        opt = self.inputSet.options
        vapor = self.mix.vapor
        rhof, rhog = self.fluid.RHOF, self.fluid.RHOG
        sig = self.fluid.SIGMA
        geom = self.inputSet.geometry
        area, perim = geom.AREA, geom.PERIM
        Wf = np.abs(self.rows("W", z))
        Cw = self.CW_LAM_CALC(z, 0.005)
        slip = np.ones(Wf.shape)
        err = np.ones(Wf.shape[1])
        Wv = fmax(1e-10, vapor.W(z))
        it = 0
        for it in range(1, int(opt.ENTNUMMAXITER) + 1):
            delta = (rhog / rhof) * slip * Wf / Wv * area / perim
            Cv = self.CV_WALLISTHICK_CALC(delta, 0.005)
            newslip = np.sqrt(Cw / Cv * (rhof / rhog))
            r = np.abs(newslip / slip - 1)
            if r.shape[0] == 1:
                # MATLAB max() of a row vector reduces along the row
                err = np.array([_maxall(r)])
            else:
                err = np.where(np.all(np.isnan(r), axis=0), np.nan,
                               np.nanmax(np.where(np.isnan(r), -np.inf, r), axis=0))
            slip = newslip
            if np.all(err < opt.ENTNUMTOL):
                break
        if np.all(err > opt.ENTNUMTOL):
            print("Okawa correlation : not converged")
        return Cv * rhog * self.mix.JG(z) ** 2 * delta / sig

    def OKAWAMENT(self, z, coefs):
        rhof, rhog = self.fluid.RHOF, self.fluid.RHOG
        entnum = self.ENTNUM(z)
        Refc, n = coefs[0], coefs[1]
        ke, n2 = self.OKAWACOEFS(entnum, coefs)
        ment = ke * rhof * entnum ** n2 * (rhof / rhog) ** n
        deltaRe = 100
        mult = fmin(1, fmax(0, (self.RE(z) - (Refc - deltaRe / 2)) / deltaRe))
        return mult * ment

    @staticmethod
    def OKAWACOEFS(entnum, coefs):
        coefs = np.asarray(coefs, dtype=float)
        n2array = coefs[3::2]
        entbp = coefs[4::2]
        ef = np.asarray(entnum, dtype=float).reshape(-1, order="F")
        ke = np.empty(ef.size)
        n2 = np.empty(ef.size)
        for k in range(ef.size):
            kearray = [coefs[2]]
            for i in np.flatnonzero(entbp - ef[k] <= 0):
                # MATLAB: kearray(i+1) = kearray(i)*entbp(i)^n2(i)/entbp(i)^n2(i+1)
                while len(kearray) <= i:
                    kearray.append(0.0)
                val = kearray[i] * entbp[i] ** n2array[i] / entbp[i] ** n2array[i + 1]
                if len(kearray) == i + 1:
                    kearray.append(val)
                else:
                    kearray[i + 1] = val
            ke[k] = kearray[-1]
            n2[k] = n2array[len(kearray) - 1]
        shape = np.shape(entnum)
        return ke.reshape(shape, order="F"), n2.reshape(shape, order="F")


def _mask_vals(src, mask):
    """Values of ``src(mask)`` in numpy C-order positions matching ``dst[mask] = ...``."""
    return np.asarray(src)[np.asarray(mask, dtype=bool)]
