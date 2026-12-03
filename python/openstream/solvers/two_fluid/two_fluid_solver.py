"""Port of ``+Solvers/+TwoFluid/@TwoFluidSolver``."""

from __future__ import annotations

import time as _time

import numpy as np

from ... import input_enums as E
from ...mlab import colon
from ..base import AbstractSolver, CreateITR, SolverState, copy_struct
from ..mixture.mixture_solver import MixtureSolver
from .fields import Liquid, TFMixture, Vapor

fmax = np.fmax
fmin = np.fmin


class TwoFluidSolver(AbstractSolver):
    def __init__(self, inputSet, mixSolver=None, **_ignored):
        if mixSolver is None:
            mixSolver = MixtureSolver(inputSet)
        super().__init__(inputSet)
        self.mixSolver = mixSolver
        self.liquidInit = self.vaporInit = self.liquid = self.vapor = None
        if self.mixSolver.STATE == SolverState.UNSOLVED:
            self.mixSolver.solve()
        self.initializeSolver()

    def initializeSolver(self):
        for p in ["NZ", "NTIME", "TIME", "DT", "Z", "DZ", "fluid", "boundaryConditions"]:
            setattr(self, p, getattr(self.mixSolver, p))
        mixArr = self.mixSolver.mixture
        NZ = self.NZ
        ITRl = CreateITR(NZ, ["N", "DW", "DU", "DH"])
        ITRv = CreateITR(NZ, ["N", "DW", "DU", "DH"])
        liqArr, vapArr = [], []
        for t in range(self.NTIME):
            liq, vap = Liquid(), Vapor()
            mix = mixArr[t]
            fluid = self.fluid[t]
            liq.inputSet = self.inputSet
            liq.fluid = fluid
            vap.DZ = self.DZ
            liq.NZ, liq.DZ, liq.Z = NZ, self.DZ, self.Z
            liq.NTIME, liq.DT, liq.TIME, liq.TIDX = self.NTIME, self.DT, np.float64(self.TIME[t, 0]), t + 1
            for p in ["NZ", "Z", "NTIME", "DT", "TIME", "TIDX", "inputSet", "fluid"]:
                setattr(vap, p, getattr(liq, p))
            liq.mix = TFMixture(mix, liq, vap)
            vap.mix = liq.mix
            liq.W = mix.liquid.W().copy()
            vap.W = mix.vapor.W().copy()
            liq.U = mix.liquid.U().copy()
            vap.U = mix.vapor.U().copy()
            liq.H = fmin(mix.H, fluid.HF)
            vap.H = fmax(mix.H, fluid.HG)
            liq.ITR = copy_struct(ITRl)
            vap.ITR = copy_struct(ITRv)
            liqArr.append(liq)
            vapArr.append(vap)
        self.liquid = liqArr
        self.vapor = vapArr
        n = int(self.inputSet.options.SSMAXITER)
        # NOTE: copies share the TFMixture handle of time step 1 (as in MATLAB)
        self.liquidInit = [liqArr[0].copy() for _ in range(n)]
        self.vaporInit = [vapArr[0].copy() for _ in range(n)]
        dt = self.inputSet.options.SSTSTEP
        tinit = colon(0.0, dt, dt * (n - 1))
        for i in range(n):
            for f in (self.liquidInit[i], self.vaporInit[i]):
                f.TIME, f.DT, f.NTIME, f.TIDX = np.float64(tinit[i]), dt, n, i + 1
        self.STATE = SolverState.UNSOLVED

    def solve(self):
        log = self.inputSet.session.log
        log.diaryOn()
        log.openLog(keepLogOpen=True)
        if self.STATE != SolverState.UNSOLVED:
            raise RuntimeError("OpenSTREAM:TwoFluidSolver:SolverInitializationRequired This solver needs to be reinitialized before solving.")
        self.log("\n\n-------------------------------------------- Two-fluid solver run initiated --------------------------------------------\n")
        try:
            self._solver(True)
            if self.STATE == SolverState.INITIALSTEPCONVERGED:
                self._solver(False)
            elif len(self.liquid) > 1:
                self.log("\t\tSkipping transient solver ...\n")
        except Exception:
            log.closeLog()
            log.diaryOff()
            raise
        self.log("\n-------------------------------------------- Two-fluid solver run completed --------------------------------------------\n\n")
        log.closeLog()
        log.diaryOff()
        self.log("Output directory: %s\n\n", self.inputSet.session.directory)

    def _solver(self, solveINIT):
        if solveINIT:
            self.log("\nSolve steady-state ...\n")
            liquid, vapor = self.liquidInit, self.vaporInit
            fluid = [self.fluid[0]] * len(liquid)
            n = int(self.inputSet.options.SSMAXITER)
            mix = [self.mixSolver.mixture[0].copy() for _ in range(n)]
        else:
            if len(self.liquid) < 2:
                return
            self.log("\nSolve transient ...\n")
            liquid, vapor, fluid, mix = self.liquid, self.vapor, self.fluid, self.mixSolver.mixture
        self.STATE = SolverState.SOLVEDCONVERGED
        model = self.inputSet.model
        o = self.inputSet.options
        DZ = self.DZ
        t0 = _time.time()
        MAXITER = int(o.MAXITER)

        for tIdx in range(1, len(liquid)):
            timestepconverged = True
            lt, lp, vt, vp = liquid[tIdx], liquid[tIdx - 1], vapor[tIdx], vapor[tIdx - 1]
            self.log("Time %5.2f [s]", lt.TIME)
            DT = lt.DT
            lp.copyFlowProperties(lt)
            vp.copyFlowProperties(vt)
            for z in range(1, self.NZ):
                zi = np.array([z])
                Wlold, Ulold, Hlold = np.float64(lp.W[z, 0]), np.float64(lp.U[z, 0]), np.float64(lp.H[z, 0])
                Wlups, Ulups, Hlups = np.float64(lt.W[z - 1, 0]), np.float64(lt.U[z - 1, 0]), np.float64(lt.H[z - 1, 0])
                Wvold, Uvold, Hvold = np.float64(vp.W[z, 0]), np.float64(vp.U[z, 0]), np.float64(vp.H[z, 0])
                Wvups, Uvups, Hvups = np.float64(vt.W[z - 1, 0]), np.float64(vt.U[z - 1, 0]), np.float64(vt.H[z - 1, 0])
                for itr in range(1, MAXITER + 1):
                    Wliter, Uliter, Hliter = np.float64(lt.W[z, 0]), np.float64(lt.U[z, 0]), np.float64(lt.H[z, 0])
                    Wviter, Uviter, Hviter = np.float64(vt.W[z, 0]), np.float64(vt.U[z, 0]), np.float64(vt.H[z, 0])

                    Mtot = np.float64(np.sum(lt.MTOT(vt, zi)))
                    Wlnew = Uliter * (Wlups + Wlold / Ulold * DZ / DT + Mtot * DZ) / (Uliter + DZ / DT)
                    lt.W[z, 0] = (1 - o.RELAXWL) * Wliter + o.RELAXWL * Wlnew

                    Mtot = np.float64(np.sum(vt.MTOT(lt, zi)))
                    Wvnew = Uviter * (Wvups + Wvold / Uvold * DZ / DT + Mtot * DZ) / (Uviter + DZ / DT)
                    vt.W[z, 0] = (1 - o.RELAXWV) * Wviter + o.RELAXWV * Wvnew

                    ml = model.MOMENTLIQUID
                    if ml == E.MOMENTLIQUID.MIXTURE:
                        Ulnew = Uliter
                    elif ml == E.MOMENTLIQUID.SLIP:
                        Ulnew = np.float64(lt.USLIP(vt, zi)[0, 0])
                    else:
                        Ftot = np.float64(lt.FTOT(vt, zi)[0, 0])
                        Ftot = Ftot / (Wliter / Uliter)
                        if Wliter <= 1e-3:
                            Ftot = 0.0
                        Ulnew = (Uliter * Ulups + Ulold * DZ / DT + Ftot * DZ) / (Uliter + DZ / DT)
                        Ulnew = np.float64(fmin(fmax(Ulnew, 0), 1.5 * np.float64(mix[tIdx].liquid.U(zi)[0, 0])))
                        if Wliter <= 1e-3:
                            Ulnew = Uliter
                    lt.U[z, 0] = (1 - o.RELAXUL) * Uliter + o.RELAXUL * Ulnew

                    mg = model.MOMENTGAS
                    if mg == E.MOMENTGAS.MIXTURE:
                        Uvnew = Uviter
                    elif mg == E.MOMENTGAS.SLIP:
                        Uvnew = np.float64(vt.USLIP(lt, zi)[0, 0])
                    else:
                        Ftot = np.float64(vt.FTOT(lt, zi)[0, 0])
                        Ftot = Ftot / (Wviter / Uviter)
                        if Wviter <= 1e-3:
                            Ftot = 0.0
                        Uvnew = (Uviter * Uvups + Uvold * DZ / DT + Ftot * DZ) / (Uviter + DZ / DT)
                        Uvnew = np.float64(fmin(fmax(Uvnew, 0), 1.5 * np.float64(mix[tIdx].vapor.U(zi)[0, 0])))
                        if Wviter <= 1e-3:
                            Uvnew = Uviter
                    vt.U[z, 0] = (1 - o.RELAXUV) * Uviter + o.RELAXUV * Uvnew

                    Htot = np.float64(np.sum(lt.HTOT(vt, zi)))
                    Htot = Htot / (Wliter / Uliter)
                    if Wliter <= 1e-3:
                        Htot = 0.0
                    Hlnew = (Hlups * Uliter + Hlold * DZ / DT + Htot * DZ) / (Uliter + DZ / DT)
                    lt.H[z, 0] = (1 - o.RELAXHL) * Hliter + o.RELAXHL * Hlnew

                    Htot = np.float64(np.sum(vt.HTOT(lt, zi)))
                    Htot = Htot / (Wviter / Uviter)
                    if Wviter <= 1e-3:
                        Htot = 0.0
                    Hvnew = (Hvups * Uviter + Hvold * DZ / DT + Htot * DZ) / (Uviter + DZ / DT)
                    vt.H[z, 0] = (1 - o.RELAXHV) * Hviter + o.RELAXHV * Hvnew

                    dWl = abs(np.float64(lt.W[z, 0]) - Wliter)
                    dWv = abs(np.float64(vt.W[z, 0]) - Wviter)
                    dUl = abs(np.float64(lt.U[z, 0]) - Uliter)
                    dUv = abs(np.float64(vt.U[z, 0]) - Uviter)
                    dHl = abs(np.float64(lt.H[z, 0]) - Hliter)
                    dHv = abs(np.float64(vt.H[z, 0]) - Hviter)
                    if (dWl < o.ERRORW and dWv < o.ERRORW and dUl < o.ERRORU and dUv < o.ERRORU
                            and dHl < o.ERRORH and dHv < o.ERRORH):
                        break
                    elif itr == MAXITER:
                        timestepconverged = False
                        self.STATE = SolverState.SOLVEDNOTCONVERGED
                        break
                lt.ITR["N"][z, 0], lt.ITR["DW"][z, 0], lt.ITR["DU"][z, 0], lt.ITR["DH"][z, 0] = itr, dWl, dUl, dHl
                vt.ITR["N"][z, 0], vt.ITR["DW"][z, 0], vt.ITR["DU"][z, 0], vt.ITR["DH"][z, 0] = itr, dWv, dUv, dHv

            N = lt.ITR["N"].ravel()
            self.log("\tmax point iter = %3d in node %3d, max errors: Wl = %.7f [kg/s], Wv = %.7f [kg/s], Ul = %.7f [m/s], Uv = %.7f [m/s], Hl = %.5f [J/kg], Hv = %.5f [J/kg]                    \r",
                     int(N.max()), int(np.argmax(N)) + 1, np.nanmax(lt.ITR["DW"]), np.nanmax(vt.ITR["DW"]),
                     np.nanmax(lt.ITR["DU"]), np.nanmax(vt.ITR["DU"]), np.nanmax(lt.ITR["DH"]), np.nanmax(vt.ITR["DH"]))
            tDWl = np.nanmax(np.abs(lt.W - lp.W))
            tDUl = np.nanmax(np.abs(lt.U - lp.U))
            tDHl = np.nanmax(np.abs(lt.H - lp.H))
            tDWv = np.nanmax(np.abs(vt.W - vp.W))
            tDUv = np.nanmax(np.abs(vt.U - vp.U))
            tDHv = np.nanmax(np.abs(vt.H - vp.H))
            if solveINIT:
                if (tDWl < o.SSCONVW and tDWv < o.SSCONVW and tDUl < o.SSCONVU and tDUv < o.SSCONVU
                        and tDHl < o.SSCONVH and tDHv < o.SSCONVH):
                    if not timestepconverged:
                        self.warning("Temporal convergence reached, but point convergence criteria was not reached in the final pseudo-time step")
                    self.STATE = SolverState.INITIALSTEPCONVERGED
                    self.log("\n\t\tSTEADY-STATE CONVERGED            max errors: Wl = %.7f [kg/s], Wv = %.7f [kg/s], Ul = %.7f [m/s], Uv = %.7f [m/s], Hl = %.5f [J/kg], Hv = %.5f [J/kg]\r",
                             tDWl, tDWv, tDUl, tDUv, tDHl, tDHv)
                    self.liquidInit = self.liquidInit[: tIdx + 1]
                    self.vaporInit = self.vaporInit[: tIdx + 1]
                    self.liquidInit[-1].copyFlowProperties(self.liquid[0])
                    self.vaporInit[-1].copyFlowProperties(self.vapor[0])
                    break
                elif tIdx < len(liquid) - 1:
                    self.liquidInit[tIdx].copyFlowProperties(self.liquidInit[tIdx + 1])
                    self.vaporInit[tIdx].copyFlowProperties(self.vaporInit[tIdx + 1])
                else:
                    self.STATE = SolverState.INITIALSTEPNOTCONVERGED
                    self.log("\n\t\tSTEADY-STATE FAILED TO CONVERGE   max errors: Wl = %.7f [kg/s], Wv = %.7f [kg/s], Ul = %.7f [m/s], Uv = %.7f [m/s], Hl = %.5f [J/kg], Hv = %.5f [J/kg]\r",
                             tDWl, tDWv, tDUl, tDUv, tDHl, tDHv)
                    self.liquidInit[-1].copyFlowProperties(self.liquid[0])
                    self.vaporInit[-1].copyFlowProperties(self.vapor[0])
        self.log("\n")
        self.log("Elapsed time: %0.2f sec\n", _time.time() - t0)
