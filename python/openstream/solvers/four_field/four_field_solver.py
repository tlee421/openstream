"""Port of ``+Solvers/+FourField/@FourFieldSolver``."""

from __future__ import annotations

import time as _time

import numpy as np

from ... import input_enums as E
from ...mlab import colon, grow_assign, interp1
from ..base import CreateITR, SolverState, copy_struct
from ..three_field.three_field_solver import ThreeFieldSolver
from .fields import Drop, Film

fmax = np.fmax
fmin = np.fmin


class FourFieldSolver(ThreeFieldSolver):
    def __init__(self, inputSet, mixSolver=None, **kwargs):
        super().__init__(inputSet, mixSolver, **kwargs)

    def initializeSolver(self):
        for p in ["NZ", "NTIME", "TIME", "DT", "Z", "DZ", "fluid", "boundaryConditions"]:
            setattr(self, p, getattr(self.mixSolver, p))
        mixArr = self.mixSolver.mixture
        model = self.inputSet.model
        geom = self.inputSet.geometry
        NW = geom.NWALL
        NZ = self.NZ
        ITRf = CreateITR(NZ, ["N", "DWL", "DU", "DFW"])
        for f in ("DWL", "DU", "DFW"):
            ITRf[f] = np.tile(ITRf[f], (1, NW))
        ITRd = CreateITR(NZ, ["N", "DU"])
        flmArr, drpArr = [], []
        for t in range(self.NTIME):
            flm, drp = Film(), Drop()
            mix = mixArr[t]
            fluid = self.fluid[t]
            flm.inputSet, flm.fluid, flm.mix = self.inputSet, fluid, mix
            flm.NZ, flm.DZ, flm.Z = NZ, self.DZ, self.Z
            flm.NTIME, flm.DT, flm.TIME, flm.TIDX = self.NTIME, self.DT, float(self.TIME[t, 0]), t + 1
            for p in ["NZ", "Z", "DZ", "NTIME", "DT", "TIME", "TIDX", "inputSet", "fluid", "mix"]:
                setattr(drp, p, getattr(flm, p))
            drp.ITR = copy_struct(ITRd)
            HFLUX = mix.HFLUX
            avg = np.tile(np.sum(HFLUX * geom.PERIM, axis=1, keepdims=True) / np.sum(geom.PERIM), (1, NW))
            evapFn = np.vstack([[[0.0]], fmax(0, np.diff(mix.X(), axis=0) / np.diff(mix.XEQ(), axis=0))])
            evapFn[~np.isfinite(evapFn)] = 1
            flm.HFLUX = mix.AFDISTR(evapFn * avg, HFLUX)
            flm.MEVAP = -flm.HFLUX / (fluid.HG - fluid.HF)
            flm.initializeBaseAndWave()
            if model.OAFENTRAINED == E.OAFENTRAINED.RATIO:
                e0 = model.OAFDROPRATIO
            else:
                e0 = self.EQUIL(flm, drp, mix, mix.OAFIDX())
            oaf = mix.OAFIDX()
            drp.W = np.full((NZ, 1), e0 * mix.OAFWL())
            drp.W = drp.W + mix.W - mix.W[oaf, 0]
            flm.initializeBaseAndWave(np.float64(mix.liquid.W(0)[0, 0]) - drp.W[0, 0], ITRf)
            flmW = flm.W[: oaf + 1, :].copy()
            flm.base.W[: oaf + 1, :] = np.tile(flm.base.W[oaf, :], (oaf + 1, 1))
            flm.wave.W[: oaf + 1, :] = fmax(0, flmW - flm.base.W[: oaf + 1, :])
            drp.W = mix.liquid.W() - np.sum(flm.W, axis=1, keepdims=True)
            drp.U = drp.USLIP()
            drp.H = np.full((NZ, 1), fluid.HF)
            flmArr.append(flm)
            drpArr.append(drp)
        self.film = flmArr
        self.drop = drpArr
        n = int(self.inputSet.options.SSMAXITER)
        self.filmInit = [flmArr[0].copy() for _ in range(n)]
        self.dropInit = [drpArr[0].copy() for _ in range(n)]
        dt = self.inputSet.options.SSTSTEP
        tinit = colon(0.0, dt, dt * (n - 1))
        for i in range(n):
            f = self.filmInit[i]
            f.TIME, f.DT, f.NTIME, f.TIDX = float(tinit[i]), dt, n, i + 1
            f.mix = self.mixSolver.mixtureInit[-1].copy()
            f.mix.TIME, f.mix.DT, f.mix.NTIME, f.mix.TIDX = float(tinit[i]), dt, n, i + 1
            f.initializeBaseAndWave()
            d = self.dropInit[i]
            d.mix = f.mix
            d.TIME, d.DT, d.NTIME, d.TIDX = float(tinit[i]), dt, n, i + 1
        self.STATE = SolverState.UNSOLVED

    def EQUIL(self, flm, drp, mix, zIdx):
        options = self.inputSet.options
        errMax = options.OAFEQUILTOL
        errMax0 = errMax
        perim = self.inputSet.geometry.PERIM
        z = np.array([int(zIdx)])
        W = np.float64(mix.liquid.W(z)[0, 0])
        Wd, delta = [], []
        err = np.inf
        k = 0
        for k in range(1, int(options.OAFEQUILMAXITER) + 1):
            if k == 1:
                Wd.append(0.5 * W)
            elif k == 2:
                Wd.append((0.7 - float(delta[0] > 0) * 0.4) * W)
            elif k == 3:
                v = float(interp1(np.array(delta), np.array(Wd), np.array([0.0]), "linear", "extrap")[0])
                Wd.append(max(min(v, W), 0))
            else:
                dd = np.diff(np.array(delta)) / np.diff(np.array(Wd))
                if np.all(dd > 0):
                    dl = np.array(delta)
                    wv = np.array(Wd)
                    ok = ~np.isnan(dl)
                    x = dl[ok]
                    if x.size >= 2 and np.unique(x).size == x.size and np.all(np.isfinite(x)):
                        v = float(interp1(x, wv[ok], np.array([0.0]), "linear", "extrap")[0])
                        Wd.append(max(min(v, W), 0))
                    else:
                        Wd.append(max(min(Wd[-1] * (1 - 20 * delta[-1]), W), 0))
                        Wd[-2] = np.nan
                        delta[-1] = np.nan
                        errMax = errMax0 * 10
                else:
                    Wd.append(max(min(Wd[-1] * (1 - 20 * delta[-1]), W), 0))
                    errMax = errMax0 * 10
            drp.setrows("W", z, Wd[-1])
            flm.distributeOAFW(((W - drp.W[z[0], 0]) * perim / np.sum(perim)).reshape(1, -1), z)
            d = (np.float64(drp.MDEP(z)[0, 0]) * np.sum(perim)
                 + np.float64(np.sum(flm.MENT(z) * perim, axis=1)[0]))
            delta.append(d)
            err = abs(d)
            if err < errMax:
                break
        e0 = drp.W[z[0], 0] / W
        if err > errMax:
            self.log("\nEquilibrium entrainment ratio at onset of annular flow not converged at node %d after %d iterations. \nLinear mass flux residual = %g kg/s/m; entrained ratio = %g.\n",
                     int(zIdx) + 1, k, err, e0)
        return e0

    def solve(self):
        log = self.inputSet.session.log
        log.diaryOn()
        log.openLog(keepLogOpen=True)
        if self.STATE != SolverState.UNSOLVED:
            raise RuntimeError("OpenSTREAM:FourFieldSolver:SolverInitializationRequired This solver needs to be reinitialized before solving.")
        self.log("\n\n------------------------------------------- Four-field solver run initiated --------------------------------------------\n")
        try:
            self._solver(True)
            if self.STATE == SolverState.INITIALSTEPCONVERGED:
                self._solver(False)
            elif len(self.film) > 1:
                self.log("\t\tSkipping transient solver ...\n")
        except Exception:
            log.closeLog()
            log.diaryOff()
            raise
        self.log("\n------------------------------------------- Four-field solver run completed --------------------------------------------\n\n")
        log.closeLog()
        log.diaryOff()
        self.log("Output directory: %s\n\n", self.inputSet.session.directory)

    def _solver(self, solveINIT):
        nwall = self.inputSet.geometry.NWALL
        if solveINIT:
            self.log("\nSolve steady-state ...\n")
            film = self.filmInit
            drop = self.dropInit
            fluid = [self.fluid[0]] * len(film)
            n = int(self.inputSet.options.SSMAXITER)
            mix = [self.mixSolver.mixture[0].copy() for _ in range(n)]
        else:
            if len(self.film) < 2:
                return
            self.log("\nSolve transient ...\n")
            film, drop, fluid, mix = self.film, self.drop, self.fluid, self.mixSolver.mixture
        base = [f.base for f in film]
        wave = [f.wave for f in film]
        self.STATE = SolverState.SOLVEDCONVERGED
        model = self.inputSet.model
        o = self.inputSet.options
        PERIM = self.inputSet.geometry.PERIM
        DZ = self.DZ
        t0 = _time.time()
        MAXITER = int(o.MAXITER)

        for tIdx in range(1, len(film)):
            timestepconverged = True
            ft, bt, bp, wt, wp, dt_, dp = film[tIdx], base[tIdx], base[tIdx - 1], wave[tIdx], wave[tIdx - 1], drop[tIdx], drop[tIdx - 1]
            self.log("Time %5.2f [s]", ft.TIME)
            DT = ft.DT
            RHOF = fluid[0].RHOF if solveINIT else fluid[tIdx].RHOF
            bp.copyFlowProperties(bt)
            wp.copyFlowProperties(wt)
            dp.copyFlowProperties(dt_)
            oaf = mix[tIdx].OAFIDX()
            eb = ft.distributeOAFW(ft.W[oaf:oaf + 1, :], np.array([oaf]))
            filmW = ft.W[: oaf + 1, :].copy()
            bt.W[: oaf + 1, :] = np.tile(eb * ft.W[oaf:oaf + 1, :], (oaf + 1, 1))
            wt.W[: oaf + 1, :] = fmax(0, filmW - bt.W[: oaf + 1, :])

            for z in range(1, self.NZ):
                zi = np.array([z])
                Wbold, Ubold = bp.W[z, :].copy(), bp.U[z, :].copy()
                Wbups, Ubups = bt.W[z - 1, :].copy(), bt.U[z - 1, :].copy()
                Wwold, Uwold, Fwold = wp.W[z, :].copy(), wp.U[z, :].copy(), wp.FREQUENCY[z, :].copy()
                Wwups, Uwups, Fwups = wt.W[z - 1, :].copy(), wt.U[z - 1, :].copy(), wt.FREQUENCY[z - 1, :].copy()
                Udold = dp.U[z, 0]
                Udups = dt_.U[z - 1, 0]
                for itr in range(1, MAXITER + 1):
                    Wbiter = bt.W[z, :].copy()
                    WLbiter = bt.WL(zi).ravel()
                    Ubiter = bt.U[z, :].copy()
                    Wwiter = wt.W[z, :].copy()
                    WLwiter = wt.WL(zi).ravel()
                    Uwiter = wt.U[z, :].copy()
                    Fwiter = wt.FREQUENCY[z, :].copy()
                    Uditer = dt_.U[z, 0]

                    Mtot_b = bt.MTOT(dt_, zi).ravel()
                    Wbnew = Ubiter * (Wbups + Wbold / Ubold * DZ / DT + PERIM * Mtot_b * DZ) / (Ubiter + DZ / DT)
                    bt.W[z, :] = (1 - o.RELAXWB) * Wbiter + o.RELAXWB * Wbnew
                    Mtot_w = wt.MTOT(dt_, zi).ravel()
                    Wwnew = Uwiter * (Wwups + Wwold / Uwold * DZ / DT + PERIM * Mtot_w * DZ) / (Uwiter + DZ / DT)
                    wt.W[z, :] = (1 - o.RELAXWW) * Wwiter + o.RELAXWW * Wwnew
                    if model.POSFILM:
                        fW = ft.W[z, :].copy()
                        wt.W[z, :] = fmax(wt.W[z, :], 0)
                        bt.W[z, :] = fmax(fW - wt.W[z, :], 0)
                    dt_.W[z, 0] = mix[tIdx].liquid.W(zi)[0, 0] - np.sum(ft.W[z, :])

                    if model.WAVEFREQUENCY == E.WAVEFREQUENCY.EQUILIBRIUM:
                        wt.FREQUENCY[z, :] = wt.EQFREQUENCY(zi).ravel()
                    else:
                        dfreq = wt.DELTAFREQ(zi).ravel()
                        Fwnew = Uwiter * (Fwups + Fwold / Uwold * DZ / DT + dfreq * DZ) / (Uwiter + DZ / DT)
                        wt.FREQUENCY[z, :] = (1 - o.RELAXFW) * Fwiter + o.RELAXFW * Fwnew

                    mb = model.MOMENTBASE
                    if mb == E.MOMENTBASE.ALGEBRAIC:
                        bt.U[z, :] = bt.UALGEBR(zi).ravel()
                    elif mb == E.MOMENTBASE.EQUILIBRIUMS:
                        bt.U[z, :] = bt.UEQUILS(zi).ravel()
                    elif mb == E.MOMENTBASE.EQUILIBRIUM:
                        bt.U[z, :] = bt.UEQUIL(dt_, zi).ravel()
                    else:
                        thick = np.abs(bt.THICK(zi)).ravel()
                        if np.all(thick > model.THINFILMTHICK):
                            Fbtot = bt.FTOT(dt_, zi).ravel()
                            Unew = (Ubups * Ubiter + Ubold * DZ / DT + Fbtot * DZ / (RHOF * thick)) / (Ubiter + DZ / DT)
                            lu = mix[tIdx].liquid.U(zi)[0, 0]
                            Unew = fmin(fmax(Unew, 0), lu)
                            bt.U[z, :] = (1 - o.RELAXUB) * Ubiter + o.RELAXUB * Unew
                            bt.U[z, :] = np.asarray(mix[tIdx].AFDISTR(lu, bt.U[z:z + 1, :], zi)).ravel()
                        else:
                            bt.U[z, :] = bt.UEQUIL(dt_, zi).ravel()

                    mw = model.MOMENTWAVE
                    if mw == E.MOMENTWAVE.ALGEBRAIC:
                        wt.U[z, :] = wt.UALGEBR(zi).ravel()
                    elif mw == E.MOMENTWAVE.EQUILIBRIUM:
                        wt.U[z, :] = wt.UEQUIL(dt_, zi).ravel()
                    else:
                        thick = fmax(np.abs(wt.THICK(zi)), model.THINWAVETHICK).ravel()
                        Fwtot = wt.FTOT(dt_, zi).ravel()
                        Unew = (Uwups * Uwiter + Uwold * DZ / DT + Fwtot * DZ / (RHOF * thick)) / (Uwiter + DZ / DT)
                        Unew = fmin(fmax(Unew, 0), mix[tIdx].vapor.U(zi)[0, 0])
                        wt.U[z, :] = (1 - o.RELAXUW) * Uwiter + o.RELAXUW * Unew
                        lu = mix[tIdx].liquid.U(zi)[0, 0]
                        wt.U[z, :] = np.asarray(mix[tIdx].AFDISTR(lu, wt.U[z:z + 1, :], zi)).ravel()

                    md = model.MOMENTDROP
                    if md == E.MOMENTDROP.SLIP:
                        dt_.U[z, 0] = dt_.USLIP(zi)[0, 0]
                    elif md == E.MOMENTDROP.ALGEBRAIC:
                        dt_.U[z, 0] = dt_.UALGEBR(ft, zi)[0, 0]
                    elif md == E.MOMENTDROP.EQUILIBRIUMS:
                        dt_.U[z, 0] = dt_.UEQUIL(ft, zi, 1)[0, 0]
                    elif md == E.MOMENTDROP.EQUILIBRIUM:
                        dt_.U[z, 0] = dt_.UEQUIL(ft, zi)[0, 0]
                    else:
                        Fdtot = dt_.FTOT(ft, zi)[0, 0]
                        Udnew = (Udups * Uditer + Udold * DZ / DT + Fdtot * DZ / RHOF) / (Uditer + DZ / DT)
                        dt_.U[z, 0] = (1 - o.RELAXUD) * Uditer + o.RELAXUD * Udnew
                        lu = mix[tIdx].liquid.U(zi)
                        dt_.U[z, 0] = mix[tIdx].AFDISTR(lu, dt_.U[z:z + 1, :], zi)[0, 0]

                    dWLb = np.abs(bt.WL(zi).ravel() - WLbiter)
                    dUb = np.abs(bt.U[z, :] - Ubiter)
                    dWLw = np.abs(wt.WL(zi).ravel() - WLwiter)
                    dUw = np.abs(wt.U[z, :] - Uwiter)
                    dFw = np.abs(wt.FREQUENCY[z, :] - Fwiter)
                    dUd = abs(dt_.U[z, 0] - Uditer)
                    if (np.all(dWLb < o.ERRORWF) and np.all(dUb < o.ERRORUF) and np.all(dWLw < o.ERRORWF)
                            and np.all(dUw < o.ERRORUF) and np.all(dFw < o.ERRORFW) and dUd < o.ERRORUD):
                        break
                    elif itr == MAXITER:
                        timestepconverged = False
                        self.STATE = SolverState.SOLVEDNOTCONVERGED
                        break

                bt.ITR["N"][z, 0] = itr
                bt.ITR["DWL"][z, :nwall] = dWLb
                bt.ITR["DU"][z, :nwall] = dUb
                wt.ITR["N"][z, 0] = itr
                wt.ITR["DWL"][z, :nwall] = dWLw
                wt.ITR["DU"][z, :nwall] = dUw
                # NOTE: MATLAB creates/grows the field DF (ITR has DFW)
                wt.ITR["DF"] = grow_assign(wt.ITR.get("DF", np.zeros((0, 0))), np.array([z]), dFw.reshape(1, -1))
                dt_.ITR["N"][z, 0] = itr
                dt_.ITR["DU"][z, 0] = dUd

            Nb = bt.ITR["N"].ravel()
            Nw = wt.ITR["N"].ravel()
            maxNb, zb = Nb.max(), int(np.argmax(Nb)) + 1
            maxNw, zw = Nw.max(), int(np.argmax(Nw)) + 1
            maxN, which = (maxNb, zb) if maxNb >= maxNw else (maxNw, zw)
            self.log("\tmax point iter = %3d in node %3d, max errors: Wb = %.7f [kg/s/m], Ub = %.5f [m/s], Ww = %.7f [kg/s/m], Uw = %.5f [m/s], Fw = %.5f [Hz], Ud = %.5f [m/s]                    \r",
                     int(maxN), which, np.nanmax(bt.ITR["DWL"]), np.nanmax(bt.ITR["DU"]), np.nanmax(wt.ITR["DWL"]),
                     np.nanmax(wt.ITR["DU"]), np.nanmax(wt.ITR["DF"]), np.nanmax(dt_.ITR["DU"]))
            tDWLb = np.nanmax(np.abs(bt.WL() - bp.WL()))
            tDUb = np.nanmax(np.abs(bt.U - bp.U))
            tDWLw = np.nanmax(np.abs(wt.WL() - wp.WL()))
            tDUw = np.nanmax(np.abs(wt.U - wp.U))
            tDFw = np.nanmax(np.abs(wt.FREQUENCY - wp.FREQUENCY))
            tDUd = np.nanmax(np.abs(dt_.U - dp.U))
            if solveINIT:
                if (tDWLb < o.SSCONVWF and tDUb < o.SSCONVUF and tDWLw < o.SSCONVWF and tDUw < o.SSCONVUF
                        and tDUd < o.SSCONVUD):
                    if not timestepconverged:
                        self.warning("Temporal convergence reached, but point convergence criteria was not reached in the final pseudo-time step")
                    self.STATE = SolverState.INITIALSTEPCONVERGED
                    self.log("\n\t\tSTEADY-STATE CONVERGED            max errors: Wb = %.7f [kg/s/m], Ub = %.5f [m/s], Ww = %.7f [kg/s/m], Uw = %.5f [m/s], Fw = %.5f [Hz], Ud = %.5f [m/s]\r",
                             tDWLb, tDUb, tDWLw, tDUw, tDFw, tDUd)
                    self.filmInit = self.filmInit[: tIdx + 1]
                    self.dropInit = self.dropInit[: tIdx + 1]
                    self.filmInit[-1].copyFlowProperties(self.film[0])
                    self.dropInit[-1].copyFlowProperties(self.drop[0])
                    break
                elif tIdx < len(film) - 1:
                    self.filmInit[tIdx].copyFlowProperties(self.filmInit[tIdx + 1])
                    self.dropInit[tIdx].copyFlowProperties(self.dropInit[tIdx + 1])
                else:
                    self.STATE = SolverState.INITIALSTEPNOTCONVERGED
                    self.log("\n\t\tSTEADY-STATE FAILED TO CONVERGE   max errors: Wb = %.7f [kg/s/m], Ub = %.5f [m/s], Ww = %.7f [kg/s/m], Uw = %.5f [m/s], Fw = %.5f [Hz], Ud = %.5f [m/s]\r",
                             tDWLb, tDUb, tDWLw, tDUw, tDFw, tDUd)
                    self.log("\n\t\tIncreasing steady state iterations (options.SSMAXITER) may help.")
                    self.filmInit[-1].copyFlowProperties(self.film[0])
                    self.dropInit[-1].copyFlowProperties(self.drop[0])
        self.log("\n")
        self.log("Elapsed time: %0.2f sec\n", _time.time() - t0)
