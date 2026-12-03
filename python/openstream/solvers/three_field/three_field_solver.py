"""Port of ``+Solvers/+ThreeField/@ThreeFieldSolver`` (constructor, init, EQUIL, solve)."""

from __future__ import annotations

import time as _time

import numpy as np

from ... import input_enums as E
from ...mlab import interp1
from ..base import AbstractSolver, CreateITR, SolverMode, SolverState, copy_struct
from ..mixture.mixture_solver import MixtureSolver
from .fields import Drop, Film

fmax = np.fmax
fmin = np.fmin


class ThreeFieldSolver(AbstractSolver):
    def __init__(self, inputSet, mixSolver=None, solverMode=SolverMode.NEW, initSolver=True, prevSolution=None):
        if mixSolver is None:
            mixSolver = MixtureSolver(inputSet)
        super().__init__(inputSet)
        self.NZ = 0
        self.NTIME = 0
        self.TIME = np.zeros((1, 1))
        self.DT = 0.0
        self.Z = np.ones((1, 1))
        self.DZ = 0.0
        self.fluid = None
        self.boundaryConditions = None
        self.filmInit = self.dropInit = self.film = self.drop = None
        self.previousSolution = None
        self.STATE = SolverState.UNSOLVED
        self.mixSolver = mixSolver
        solverMode = SolverMode.parse(solverMode)
        if solverMode == SolverMode.CONTINUE:
            if prevSolution is None:
                raise ValueError("THREEFIELDSOLVER:InputArgumentsError The previous solution was not provided")
            self.previousSolution = prevSolution
        self.SOLVERMODE = solverMode
        if self.mixSolver.STATE == SolverState.UNSOLVED:
            self.mixSolver.solve()
        if initSolver:
            self.initializeSolver()

    # ------------------------------------------------------------------
    def initializeSolver(self):
        for p in ["NZ", "NTIME", "TIME", "DT", "Z", "DZ", "fluid", "boundaryConditions"]:
            setattr(self, p, getattr(self.mixSolver, p))
        mixArr = self.mixSolver.mixture
        model = self.inputSet.model
        geom = self.inputSet.geometry
        NW = geom.NWALL
        NZ = self.NZ
        ITRf = CreateITR(NZ, ["N", "DWL", "DU"])
        ITRf["DWL"] = np.tile(ITRf["DWL"], (1, NW))
        ITRf["DU"] = np.tile(ITRf["DU"], (1, NW))
        ITRd = CreateITR(NZ, ["N", "DU"])

        flmArr, drpArr = [], []
        for t in range(self.NTIME):
            flm, drp = Film(), Drop()
            mix = mixArr[t]
            fluid = self.fluid[t]
            flm.inputSet = self.inputSet
            flm.fluid = fluid
            flm.mix = mix
            drp.DZ = self.DZ
            flm.NZ, flm.DZ, flm.Z = NZ, self.DZ, self.Z
            flm.NTIME, flm.DT, flm.TIME, flm.TIDX = self.NTIME, self.DT, np.float64(self.TIME[t, 0]), t + 1
            for p in ["NZ", "Z", "NTIME", "DT", "TIME", "TIDX", "inputSet", "fluid", "mix"]:
                setattr(drp, p, getattr(flm, p))

            HFLUX = mix.HFLUX
            avg = np.sum(HFLUX * geom.PERIM, axis=1, keepdims=True) / np.sum(geom.PERIM)
            avg = np.tile(avg, (1, NW))
            X = mix.X()
            XEQ = mix.XEQ()
            evapFn = np.vstack([[[0.0]], fmax(0, np.diff(X, axis=0) / np.diff(XEQ, axis=0))])
            evapFn[~np.isfinite(evapFn)] = 1
            flm.HFLUX = mix.AFDISTR(evapFn * avg, HFLUX)
            flm.MEVAP = -flm.HFLUX / (fluid.HG - fluid.HF)

            if model.OAFENTRAINED == E.OAFENTRAINED.RATIO:
                e0 = model.OAFDROPRATIO
            else:
                e0 = self.EQUIL(flm, drp, mix, mix.OAFIDX())

            drp.W = np.full((NZ, 1), e0 * mix.OAFWL())
            drp.W = drp.W + mix.W - mix.W[mix.OAFIDX(), 0]
            flm.setrows("W", 0, (np.float64(mix.liquid.W(0)[0, 0]) - np.float64(drp.W[0, 0])) * geom.PERIM / np.sum(geom.PERIM))
            flm.W = flm.W[0:1, :] + np.cumsum(flm.MEVAP, axis=0) * geom.PERIM * self.DZ
            flm.W = fmax(0, flm.W)
            drp.W = mix.liquid.W() - np.sum(flm.W, axis=1, keepdims=True)
            drp.U = drp.USLIP()
            flm.U = flm.UALGEBR()
            drp.H = np.full((NZ, 1), fluid.HF)
            flm.H = np.full((NZ, 1), fluid.HF)
            flm.ITR = copy_struct(ITRf)
            drp.ITR = copy_struct(ITRd)
            flmArr.append(flm)
            drpArr.append(drp)
        self.film = flmArr
        self.drop = drpArr

        if self.SOLVERMODE == SolverMode.CONTINUE:
            prev = self.previousSolution
            for t in range(np.size(prev.TIME)):
                prev.drop[t].copyFlowProperties(self.drop[t], copyMode="continue")
                prev.film[t].copyFlowProperties(self.film[t], copyMode="continue")

        n = int(self.inputSet.options.SSMAXITER)
        self.filmInit = [flmArr[0].copy() for _ in range(n)]
        self.dropInit = [drpArr[0].copy() for _ in range(n)]
        dt = self.inputSet.options.SSTSTEP
        from ...mlab import colon
        tinit = colon(0.0, dt, dt * (n - 1))
        for i in range(n):
            f = self.filmInit[i]
            f.TIME, f.DT, f.NTIME, f.TIDX = np.float64(tinit[i]), dt, n, i + 1
            f.mix = self.mixSolver.mixtureInit[-1].copy()
            f.mix.TIME, f.mix.DT, f.mix.NTIME, f.mix.TIDX = np.float64(tinit[i]), dt, n, i + 1
            d = self.dropInit[i]
            d.mix = f.mix
            d.TIME, d.DT, d.NTIME, d.TIDX = np.float64(tinit[i]), dt, n, i + 1
        self.STATE = SolverState.UNSOLVED

    # ------------------------------------------------------------------
    def EQUIL(self, flm, drp, mix, zIdx):
        options = self.inputSet.options
        errMax = options.OAFEQUILTOL
        errMax0 = errMax
        nwall = self.inputSet.geometry.NWALL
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
                Wd.append((0.7 - np.float64(delta[0] > 0) * 0.4) * W)
            else:
                dd = np.diff(np.array(delta)) / np.diff(np.array(Wd))
                if np.all(dd > 0):
                    dl = np.array(delta)
                    wv = np.array(Wd)
                    ok = ~np.isnan(dl)
                    x = dl[ok]
                    if x.size >= 2 and np.unique(x).size == x.size and np.all(np.isfinite(x)):
                        val = np.float64(interp1(x, wv[ok], np.array([0.0]), "linear", "extrap")[0])
                        Wd.append(max(min(val, W), 0))
                    else:
                        Wd.append(max(min(Wd[-1] * (1 - 20 * delta[-1]), W), 0))
                        Wd[-2] = np.nan
                        delta[-1] = np.nan
                        errMax = errMax0 * 10
                else:
                    Wd.append(max(min(Wd[-1] * (1 - 20 * delta[-1]), W), 0))
                    errMax = errMax0 * 10
            drp.setrows("W", z, Wd[-1])
            flm.setrows("W", z, (W - np.float64(drp.W[z[0], 0])) * perim / np.sum(perim))
            d = (np.float64(drp.MDEP(z, False)[0, 0]) * np.sum(perim)
                 + np.float64(np.sum(flm.MENT(z) * perim, axis=1)[0]))
            delta.append(d)
            err = abs(d)
            if err < errMax:
                break
        e0 = np.float64(drp.W[z[0], 0]) / W
        if err > errMax:
            self.log("\nEquilibrium entrainment ratio at onset of annular flow not converged at node %d after %d iterations. \nLinear mass flux residual = %g kg/s/m; entrained ratio = %g.\n",
                     int(zIdx) + 1, k, err, e0)
        return e0

    # ------------------------------------------------------------------
    def solve(self):
        log = self.inputSet.session.log
        log.diaryOn()
        log.openLog(keepLogOpen=True)
        if self.STATE != SolverState.UNSOLVED:
            raise RuntimeError("OpenSTREAM:ThreeFieldSolver:SolverInitializationRequired This solver needs to be reinitialized before solving.")
        self.log("\n\n------------------------------------------- Three-field solver run initiated -------------------------------------------\n")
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
        self.log("\n------------------------------------------- Three-field solver run completed -------------------------------------------\n\n")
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
        self.STATE = SolverState.SOLVEDCONVERGED
        model = self.inputSet.model
        options = self.inputSet.options
        geom = self.inputSet.geometry
        PERIM = geom.PERIM
        DZ = self.DZ
        t0 = _time.time()
        MAXITER = int(options.MAXITER)

        for tIdx in range(1, len(film)):
            timestepconverged = True
            ft, fp, dt_, dp = film[tIdx], film[tIdx - 1], drop[tIdx], drop[tIdx - 1]
            self.log("Time %5.2f [s]", ft.TIME)
            DT = ft.DT
            RHOF = fluid[0].RHOF if solveINIT else fluid[tIdx].RHOF
            fp.copyFlowProperties(ft)
            dp.copyFlowProperties(dt_)

            for z in range(1, self.NZ):
                zi = np.array([z])
                Wfold = fp.W[z, :].copy()
                Ufold = fp.U[z, :].copy()
                Wfups = ft.W[z - 1, :].copy()
                Ufups = ft.U[z - 1, :].copy()
                Udold = np.float64(dp.U[z, 0])
                Udups = np.float64(dt_.U[z - 1, 0])
                for itr in range(1, MAXITER + 1):
                    Wfiter = ft.W[z, :].copy()
                    WLiter = ft.WL(zi).ravel()
                    Ufiter = ft.U[z, :].copy()
                    Uditer = np.float64(dt_.U[z, 0])

                    Mtot = ft.MTOT(dt_, zi).ravel()
                    Wfnew = Ufiter * (Wfups + Wfold / Ufold * DZ / DT + PERIM * Mtot * DZ) / (Ufiter + DZ / DT)
                    ft.W[z, :] = (1 - options.RELAXWF) * Wfiter + options.RELAXWF * Wfnew
                    if model.POSFILM:
                        ft.W[z, :] = fmax(ft.W[z, :], 0)

                    mf = model.MOMENTFILM
                    if mf == E.MOMENTFILM.ALGEBRAIC:
                        ft.U[z, :] = ft.UALGEBR(zi).ravel()
                    elif mf == E.MOMENTFILM.EQUILIBRIUMS:
                        ft.U[z, :] = ft.UEQUILS(zi).ravel()
                    elif mf == E.MOMENTFILM.EQUILIBRIUM:
                        ft.U[z, :] = ft.UEQUIL(dt_, zi).ravel()
                    elif mf == E.MOMENTFILM.FULL:
                        thick = fmax(np.abs(ft.THICK(zi)), model.THINFILMTHICK).ravel()
                        if np.all(thick > model.THINFILMTHICK):
                            Fftot = ft.FTOT(dt_, zi).ravel()
                            Unew = (Ufups * Ufiter + Ufold * DZ / DT + Fftot * DZ / (RHOF * thick)) / (Ufiter + DZ / DT)
                            lu = np.float64(mix[tIdx].liquid.U(zi)[0, 0])
                            Unew = fmin(fmax(Unew, 0), lu)
                            ft.U[z, :] = (1 - options.RELAXUF) * Ufiter + options.RELAXUF * Unew
                            ft.U[z, :] = np.asarray(mix[tIdx].AFDISTR(lu, ft.U[z:z + 1, :], zi)).ravel()
                        else:
                            ft.U[z, :] = ft.UEQUIL(dt_, zi).ravel()

                    dt_.W[z, 0] = np.float64(mix[tIdx].liquid.W(zi)[0, 0]) - np.float64(np.sum(ft.W[z, :]))

                    md = model.MOMENTDROP
                    if md == E.MOMENTDROP.SLIP:
                        dt_.U[z, 0] = np.float64(dt_.USLIP(zi)[0, 0])
                    elif md == E.MOMENTDROP.ALGEBRAIC:
                        dt_.U[z, 0] = np.float64(dt_.UALGEBR(ft, zi)[0, 0])
                    elif md == E.MOMENTDROP.EQUILIBRIUMS:
                        dt_.U[z, 0] = np.float64(dt_.UEQUIL(ft, zi, 1)[0, 0])
                    elif md == E.MOMENTDROP.EQUILIBRIUM:
                        dt_.U[z, 0] = np.float64(dt_.UEQUIL(ft, zi)[0, 0])
                    elif md == E.MOMENTDROP.FULL:
                        Fdtot = np.float64(dt_.FTOT(ft, zi)[0, 0])
                        Udnew = (Udups * Uditer + Udold * DZ / DT + Fdtot * DZ / RHOF) / (Uditer + DZ / DT)
                        dt_.U[z, 0] = (1 - options.RELAXUD) * Uditer + options.RELAXUD * Udnew
                        lu = mix[tIdx].liquid.U(zi)
                        dt_.U[z, 0] = np.float64(mix[tIdx].AFDISTR(lu, dt_.U[z:z + 1, :], zi)[0, 0])

                    dWL = np.abs(ft.WL(zi).ravel() - WLiter)
                    dUf = np.abs(ft.U[z, :] - Ufiter)
                    dUd = abs(np.float64(dt_.U[z, 0]) - Uditer)
                    if np.all(dWL < options.ERRORWF) and np.all(dUf < options.ERRORUF) and dUd < options.ERRORUD:
                        break
                    elif itr == MAXITER:
                        timestepconverged = False
                        self.STATE = SolverState.SOLVEDNOTCONVERGED
                        break

                ft.ITR["N"][z, 0] = itr
                ft.ITR["DWL"][z, :nwall] = dWL
                ft.ITR["DU"][z, :nwall] = dUf
                dt_.ITR["N"][z, 0] = itr
                dt_.ITR["DU"][z, 0] = dUd

            N = ft.ITR["N"].ravel()
            maxN, maxz = N.max(), int(np.argmax(N)) + 1
            self.log("\tmax point iter = %3d in node %3d, max errors: Wf = %.7f [kg/s/m], Uf = %.5f [m/s], Ud = %.5f [m/s]                    \r",
                     int(maxN), maxz, np.nanmax(ft.ITR["DWL"]), np.nanmax(ft.ITR["DU"]), np.nanmax(dt_.ITR["DU"]))
            timeDWL = np.nanmax(np.abs(ft.WL() - fp.WL()))
            timeDUf = np.nanmax(np.abs(ft.U - fp.U))
            timeDUd = np.nanmax(np.abs(dt_.U - dp.U))
            if solveINIT:
                if timeDWL < options.SSCONVWF and timeDUf < options.SSCONVUF and timeDUd < options.SSCONVUD:
                    if not timestepconverged:
                        self.warning("Temporal convergence reached, but point convergence criteria was not reached in the final pseudo-time step")
                    self.STATE = SolverState.INITIALSTEPCONVERGED
                    self.log("\n\t\tSTEADY-STATE CONVERGED            max errors: Wf = %.7f [kg/s/m], Uf = %.5f [m/s], Ud = %.5f [m/s]\r",
                             timeDWL, timeDUf, timeDUd)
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
                    self.log("\n\t\tSTEADY-STATE FAILED TO CONVERGE   max errors: Wf = %.7f [kg/s/m], Uf = %.5f [m/s], Ud = %.5f [m/s]\r",
                             timeDWL, timeDUf, timeDUd)
                    self.filmInit[-1].copyFlowProperties(self.film[0])
                    self.dropInit[-1].copyFlowProperties(self.drop[0])
        self.log("\n")
        self.log("Elapsed time: %0.2f sec\n", _time.time() - t0)
