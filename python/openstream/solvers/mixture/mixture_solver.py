"""Port of ``+Solvers/+Mixture/@MixtureSolver`` (constructor, initialisation, solve)."""

from __future__ import annotations

import copy as _copy
import time as _time

import numpy as np

from ... import input_enums as E
from ...inputs.fluid_properties import FluidProperties
from ...mlab import colon, interp1
from ..base import AbstractSolver, CreateITR, SolverMode, SolverState, copy_struct
from .mixture import Mixture
from .phases import Liquid, Vapor

fmax = np.fmax
fmin = np.fmin


class MixtureSolver(AbstractSolver):
    def __init__(self, inputSet):
        super().__init__(inputSet)
        self.NZ = 0
        self.NTIME = 0
        self.TIME = np.zeros((1, 1))
        self.DT = 0.0
        self.Z = np.ones((1, 1))
        self.DZ = 0.0
        self.fluid = None
        self.boundaryConditions = None
        self.mixtureInit = None
        self.mixture = None
        self.previousSolution = None
        self.fullSolution = None
        self.zIdx_offset = None
        self.initializeSolver()

    # ------------------------------------------------------------------
    def initializeSolver(self):
        inp = self.inputSet
        NWALL = inp.geometry.NWALL
        self.DT = inp.options.TSTEP
        self.TIME = colon(inp.bc[0].TIME, self.DT, inp.bc[-1].TIME).reshape(-1, 1)
        self.NTIME = self.TIME.shape[0]
        self.DZ = inp.geometry.LENGTH / inp.model.NNODES
        self.Z = colon(0.0, self.DZ, inp.geometry.LENGTH).reshape(-1, 1)
        self.NZ = self.Z.shape[0]
        NZ = self.NZ

        self.interpBoundaryConditions()

        DPf = ["Grav", "Wall", "Acc_z", "Acc_t", "Acc_s", "K", "Tot"]
        DP = {f: np.zeros((NZ, 1)) for f in DPf}
        MDER = {f: np.zeros((NZ, 1)) for f in ["U_z", "U_t", "U", "H_z", "H_t", "H"]}
        MRM = {f: np.zeros((NZ, NWALL)) for f in ["TCOND", "TEVAP", "WV", "X", "HV", "TV"]}
        NEARWALL = {f: np.zeros((NZ, NWALL)) for f in ["TRELAX", "W", "H", "HFLUX", "XEQ", "WBULK", "HBULK", "XBULK"]}
        ITR = CreateITR(NZ, ["N", "DW", "DP", "DPSUM", "DH", "DWV", "DHV"])
        ITR["DWV"] = np.tile(ITR["DWV"], (1, NWALL))
        ITR["DHV"] = np.tile(ITR["DHV"], (1, NWALL))

        bc = self.boundaryConditions
        self.fluid = FluidProperties.create(bc["PRESSURE"], inp.model)

        mixArr = []
        for t in range(self.NTIME):
            m = Mixture()
            m.inputSet = inp
            m.fluid = self.fluid[t]
            m.NZ = NZ
            m.DZ = self.DZ
            m.Z = self.Z
            m.NTIME = self.NTIME
            m.DT = self.DT
            m.TIME = np.float64(self.TIME[t, 0])
            m.TIDX = t + 1
            m.HFLUX = bc["HFLUX"][:, :, t].reshape(NZ, -1, order="F").copy()
            m.DP = copy_struct(DP)
            m.DPSUM = copy_struct(DP)
            m.MDER = copy_struct(MDER)
            m.MRM = copy_struct(MRM)
            m.NEARWALL = copy_struct(NEARWALL)
            m.ITR = copy_struct(ITR)
            m.cbt = np.zeros((NZ, NWALL), dtype=bool)
            m.mfbt = np.zeros((NZ, NWALL), dtype=bool)
            m.liquid = Liquid(m)
            m.vapor = Vapor(m)
            m.W = np.full((NZ, 1), np.float64(bc["MFLOW"][t]))
            m.P = np.full((NZ, 1), np.float64(bc["PRESSURE"][t]))
            m.H = np.full((NZ, 1), np.float64(bc["HIN"][t]))
            xeq0 = fmax(0, m.XEQ())
            m.MRM["WV"] = xeq0 * m.WWALL()
            m.MRM["X"] = np.tile(xeq0, (1, NWALL))
            m.MRM["HV"] = np.full((NZ, NWALL), self.fluid[t].HG)
            m.MRM["TV"] = self.fluid[t].T(m.MRM["HV"]).reshape(-1, NWALL, order="F")
            m.NEARWALL["W"] = m.WNEARWALL()
            m.NEARWALL["H"] = np.tile(m.H, (1, NWALL))
            m.NEARWALL["HFLUX"] = np.zeros((NZ, NWALL))
            m.NEARWALL["XEQ"] = np.tile(m.XEQ(), (1, NWALL))
            m.NEARWALL["WBULK"] = m.W - np.sum(m.WNEARWALL(), axis=1, keepdims=True)
            m.NEARWALL["HBULK"] = m.H.copy()
            m.NEARWALL["XBULK"] = m.XEQ().copy()
            mixArr.append(m)
        self.mixture = mixArr

        n = int(inp.options.SSMAXITER)
        self.mixtureInit = [mixArr[0].copy() for _ in range(n)]
        dt = inp.options.SSTSTEP
        for i, m in enumerate(self.mixtureInit):
            m.TIME = i * dt if i < n else 0.0
            m.DT = dt
            m.NTIME = n
            m.TIDX = i + 1
        # MATLAB initTIME = 0:dt:dt*(n-1)
        tinit = colon(0.0, dt, dt * (n - 1))
        for i, m in enumerate(self.mixtureInit):
            m.TIME = np.float64(tinit[i])
        self.STATE = SolverState.UNSOLVED

    # ------------------------------------------------------------------
    def interpBoundaryConditions(self):
        inp = self.inputSet
        bcs = inp.bc
        NZ = self.NZ
        NWALL = inp.geometry.NWALL
        out = {}
        for p in ["TIME", "PRESSURE", "HIN", "MFLOW", "POWER"]:
            y = np.array([np.float64(np.asarray(getattr(b, p)).ravel()[0]) for b in bcs])
            out[p] = np.asarray(self.timeInterpolate(y), dtype=float).ravel()
        # Wall power in space (per bc step): (NZ, NWALL)
        WZ = []
        for b in bcs:
            x = np.cumsum(np.asarray(b.WMESH, dtype=float).ravel())
            y = np.asarray(b.WPOWER, dtype=float)
            r = self.axialInterpolate(x, y)
            r = np.asarray(r).reshape(NZ, -1, order="F")
            WZ.append(r)
        WPOWERZ = np.stack(WZ, axis=2) if WZ else np.zeros((NZ, NWALL, 0))  # (NZ,NWALL,nbc)
        # Interpolate in time per wall -> (NZ, NWALL, NTIME)
        WPOWERT = np.zeros((NZ, NWALL, self.NTIME))
        for w in range(NWALL):
            y = WPOWERZ[:, w, :].reshape(NZ, -1).T  # (nbc, NZ)
            r = self.timeInterpolate(y)  # (NTIME, NZ) or unchanged (1,NZ)
            r = np.asarray(r).reshape(-1, NZ)
            WPOWERT[:, w, :] = r.T
        out["WPOWER"] = WPOWERT
        perimdz = (inp.geometry.PERIM * self.DZ).reshape(1, NWALL, 1)
        denom = np.sum(perimdz * WPOWERT[1:, :, :], axis=(0, 1)).reshape(1, 1, -1)
        out["HFLUX"] = WPOWERT * out["POWER"].reshape(1, 1, -1) / denom
        self.boundaryConditions = out
        return self

    def timeInterpolate(self, y):
        bct = np.array([np.float64(np.asarray(b.TIME).ravel()[0]) for b in self.inputSet.bc])
        if bct.size == 1:
            return y
        return interp1(bct, y, self.TIME.ravel(), self.inputSet.options.TIMEINTERP.lower())

    def axialInterpolate(self, x, y):
        Z = self.Z.ravel()
        method = self.inputSet.options.AXIALINTERP.lower()
        y = np.asarray(y, dtype=float)
        out = interp1(x, y, Z, method, "extrap")
        out = np.asarray(out)
        if out.ndim == 1:
            out = out.reshape(-1, 1)
        nanmask = np.isnan(out)
        if np.any(nanmask):
            # MATLAB: interpOut(isnan(interpOut)) = interp1(x,y,Z(isnan(interpOut)),'linear','extrap')
            Zl = np.tile(Z.reshape(-1, 1), (1, out.shape[1]))
            zq = Zl.reshape(-1, order="F")[np.flatnonzero(nanmask.reshape(-1, order="F"))]
            fill = interp1(x, y, zq, "linear", "extrap")
            fill = np.asarray(fill).reshape(-1, order="F")
            of = out.reshape(-1, order="F")
            of[np.flatnonzero(nanmask.reshape(-1, order="F"))] = fill[: np.count_nonzero(nanmask)]
            out = of.reshape(out.shape, order="F")
        return out

    # ------------------------------------------------------------------
    def subset(self, start_zIdx, subsetSize, inputSet=None, numNodes=None):
        """Subset of a solved mixture solver. ``start_zIdx`` is 1-based (MATLAB)."""
        sub = _copy.copy(self)
        sub.inputSet = inputSet
        sub.SOLVERMODE = SolverMode.SUBSET
        sub.fullSolution = self
        start_zIdx = int(start_zIdx)
        subsetSize = int(subsetSize)
        sl = np.arange(start_zIdx - 1, start_zIdx - 1 + subsetSize)  # 0-based
        sub.Z = self.Z[sl]
        sub.NZ = subsetSize
        sub.zIdx_offset = start_zIdx
        bc = dict(self.boundaryConditions)
        bc["WPOWER"] = bc["WPOWER"][sl, :, :]
        bc["HFLUX"] = bc["HFLUX"][sl, :, :]
        sub.boundaryConditions = bc

        resample = numNodes is not None and np.size(numNodes) > 0 and np.float64(numNodes) != subsetSize
        if resample:
            numNodes = np.float64(numNodes)
            if numNodes < 2 or numNodes != round(numNodes):
                raise ValueError("MIXTURESOLVER:SubsetNumNodesError numNodes must be an integer of at least 2.")
            numNodes = int(numNodes)
            zOld = sub.Z.ravel()
            zNew = np.linspace(zOld[0], zOld[-1], numNodes)
            dzNew = (zOld[-1] - zOld[0]) / (numNodes - 1)
            dzRatio = dzNew / self.DZ
            bc["HFLUX"] = interp1(zOld, bc["HFLUX"], zNew)
            bc["WPOWER"] = interp1(zOld, bc["WPOWER"], zNew) * dzRatio

        def make(src_list, full_list):
            out = []
            for t, m0 in enumerate(src_list):
                mc = m0.copy()
                mc.mixFull = m0
                mc.Z = sub.Z
                mc.NZ = sub.NZ
                mc.solver = sub
                for name in ["HFLUX", "W", "P", "H", "DP", "ITR"]:
                    val = getattr(mc, name)
                    if isinstance(val, dict):
                        nd = {}
                        for f, v in val.items():
                            nd[f] = np.asarray(v)[sl, :].copy() if np.ndim(v) == 2 else np.asarray(v)[sl].copy()
                            if name == "DP" and start_zIdx != 1:
                                nd[f] = np.asarray(full_list[t].DP[f])[sl, :].copy()
                        setattr(mc, name, nd)
                    else:
                        setattr(mc, name, np.asarray(val)[sl, :].copy())
                if resample:
                    MixtureSolver.resampleMixture(mc, ["HFLUX", "W", "P", "H", "DP", "ITR"],
                                                  zOld, zNew, dzNew, dzRatio)
                mc.liquid = Liquid(mc)
                mc.vapor = Vapor(mc)
                out.append(mc)
            return out

        sub.mixtureInit = make(self.mixtureInit, self.mixtureInit)
        sub.mixture = make(self.mixture, self.mixture)
        if resample:
            sub.Z = zNew.reshape(-1, 1)
            sub.NZ = numNodes
            sub.DZ = dzNew
        return sub

    @staticmethod
    def resampleMixture(mix, propNames, zOld, zNew, dzNew, dzRatio):
        nOld = zOld.size
        for name in propNames:
            val = getattr(mix, name)
            if name == "H":
                mix.Z = zNew.reshape(-1, 1)
                mix.NZ = zNew.size
                mix.DZ = dzNew
            if isinstance(val, dict):
                nd = dict(val)
                for f, v in val.items():
                    v = np.asarray(v)
                    if v.shape[0] != nOld:
                        continue
                    if name == "DP":
                        nd[f] = interp1(zOld, v, zNew) * dzRatio
                    else:
                        nd[f] = interp1(zOld, v, zNew, "nearest")
                    nd[f] = np.asarray(nd[f]).reshape(zNew.size, -1)
                setattr(mix, name, nd)
            elif np.asarray(val).shape[0] == nOld:
                r = interp1(zOld, np.asarray(val), zNew)
                setattr(mix, name, np.asarray(r).reshape(zNew.size, -1))
        mix.Z = zNew.reshape(-1, 1)
        mix.NZ = zNew.size
        mix.DZ = dzNew

    # ------------------------------------------------------------------
    def solve(self):
        log = self.inputSet.session.log
        log.diaryOn()
        log.openLog(keepLogOpen=True)
        if self.STATE != SolverState.UNSOLVED:
            raise RuntimeError("OpenSTREAM:MixtureSolver:SolverInitializationRequired This solver needs to be reinitialized before solving.")
        self.log("\n\n--------------------------------------------- Mixture solver run initiated ---------------------------------------------\n")
        try:
            self._solver(True)
            if self.STATE == SolverState.INITIALSTEPCONVERGED:
                self._solver(False)
            else:
                if len(self.mixture) > 1:
                    self.log("\t\tSkipping transient solver ...\n")
        except Exception:
            log.closeLog()
            log.diaryOff()
            raise
        self.log("\n--------------------------------------------- Mixture solver run completed ---------------------------------------------\n\n")
        log.closeLog()
        log.diaryOff()
        self.log("Output directory: %s\n\n", self.inputSet.session.directory)

    def _solver(self, solveINIT):
        inp = self.inputSet
        nwall = inp.geometry.NWALL
        if solveINIT:
            self.log("\nSolve steady-state ...\n")
            mix = self.mixtureInit
            fluid = [self.fluid[0]] * len(mix)
        else:
            if len(self.mixture) < 2:
                return
            self.log("\nSolve transient ...\n")
            mix = self.mixture
            fluid = self.fluid
        model = inp.model
        options = inp.options
        geom = inp.geometry
        DZ = self.DZ
        t0 = _time.time()
        MRMmodel = model.THERMALNONEQ == "MRM"
        dWv = 0.0
        dHv = 0.0
        MAXITER = int(options.MAXITER)

        for tIdx in range(1, len(mix)):
            timestepconverged = True
            mt = mix[tIdx]
            mp = mix[tIdx - 1]
            self.log("Time %5.2f [s]", mt.TIME)
            DT = mt.DT
            mp.copyFlowProperties(mt)

            for z in range(1, self.NZ):
                zi = np.array([z])
                LHGR = mt.LHGR(zi)
                Wold = np.float64(mp.W[z, 0])
                Uold = np.float64(mp.U(zi)[0, 0])
                UPold = mp.UP(zi)
                MCTold = mp.MCT(zi)
                Hold = np.float64(mp.H[z, 0])
                ECTold = np.float64(mp.ECT(zi)[0, 0])
                Uvold = np.float64(mp.vapor.U(zi)[0, 0])
                Wvold = mp.MRM["WV"][z, :].copy()
                Hvold = mp.MRM["HV"][z, :].copy()

                for itr in range(1, MAXITER + 1):
                    Witer = np.float64(mt.W[z, 0])
                    Piter = np.float64(mt.P[z, 0])
                    Hiter = np.float64(mt.H[z, 0])
                    U = np.float64(mt.U(zi)[0, 0])

                    Wnew = (np.float64(mt.W[z - 1, 0]) + Wold / Uold * DZ / DT) / (1 + DZ / U / DT)
                    mt.setW(z, (1 - options.RELAXWM) * Witer + options.RELAXWM * Wnew)

                    Pnew = np.float64(mt.P[z - 1, 0]) + np.float64(mt.DPTOT(UPold, MCTold, zi)[0, 0])
                    mt.P[z, 0] = (1 - options.RELAXPM) * Piter + options.RELAXPM * Pnew

                    dECT = -(np.float64(mt.ECT(zi)[0, 0]) - ECTold) / DT
                    Hnew = ((np.float64(mt.H[z - 1, 0]) + DZ / np.float64(mt.W[z, 0]) * (dECT + np.float64(np.sum(LHGR)))
                             + Hold / U * DZ / DT) / (1 + DZ / U / DT))
                    mt.setH(z, (1 - options.RELAXHM) * Hiter + options.RELAXHM * Hnew)

                    if MRMmodel:
                        Wviter = mt.MRM["WV"][z, :].copy()
                        Hviter = mt.MRM["HV"][z, :].copy()
                        Uv = np.float64(mt.vapor.U(zi)[0, 0])
                        WVeq = (mt.WWALL(zi) * mt.XEQ(zi)).ravel()
                        relaxt = mt.RELAXT(zi).ravel()
                        if options.MRMTIMEINT == "EULER":
                            Mvtot = mt.MTOT(zi).ravel()
                            Wvnew = Uv * (mt.MRM["WV"][z - 1, :] + (Wvold / Uvold / DT + Mvtot) * DZ) / (Uv + DZ / DT)
                            Hvtot = mt.HVTOT(zi).ravel()
                            Htot = Hvtot * Uv
                            Hvnew = (Uv * mt.MRM["HV"][z - 1, :] + (Hvold / DT + Htot) * DZ) / (Uv + DZ / DT)
                        else:
                            Mwall = mt.MWALEVAP(zi).ravel()
                            a = Uv / DZ + 1 / relaxt
                            b = mt.MRM["WV"][z - 1, :] / DZ + Mwall + WVeq / Uv / relaxt
                            Wvnew = Uv * (Wvold / Uvold * np.exp(-a * DT) - b / a * np.expm1(-a * DT))
                            Hwall = (mt.HWALEVAP(zi) + mt.HWALHEAT(zi)).ravel()
                            WV = mt.MRM["WV"][z, :].copy()
                            with np.errstate(divide="ignore", invalid="ignore"):
                                Hvwall = Hwall / WV
                                D = fmax(0, (WVeq - mt.MRM["WV"][z, :])) / mt.MRM["WV"][z, :]
                            Hvwall[WV <= 1e-8] = 0
                            D[WV <= 1e-8] = 0
                            if model.INTTRANSH == "BULK":
                                hl = np.float64(mt.liquid.H(zi)[0, 0])
                            else:
                                hl = fluid[tIdx].HF
                            a = Uv / DZ + D / relaxt
                            b = Uv * mt.MRM["HV"][z - 1, :] / DZ + D / relaxt * hl + Uv * Hvwall
                            Hvnew = Hvold * np.exp(-a * DT) - b / a * np.expm1(-a * DT)
                        Wvnew = fmax(0, Wvnew)
                        Wvnew = fmin(mt.WWALL(zi).ravel(), Wvnew)
                        mt.MRM["WV"][z, :] = (1 - options.RELAXWV) * Wviter + options.RELAXWV * Wvnew
                        mt.MRM["X"][z, :] = mt.MRM["WV"][z, :] / mt.WWALL(zi).ravel()
                        Hvnew = fmax(fluid[tIdx].HG, Hvnew)
                        Hvnew = fmax(np.float64(mt.H[z, 0]), Hvnew)
                        mt.MRM["HV"][z, :] = (1 - options.RELAXHV) * Hviter + options.RELAXHV * Hvnew
                        dWv = np.abs(mt.MRM["WV"][z, :] - Wviter)
                        dHv = np.abs(mt.MRM["HV"][z, :] - Hviter)

                    dW = abs(np.float64(mt.W[z, 0]) - Witer)
                    dP = abs(np.float64(mt.P[z, 0]) - Piter)
                    dH = abs(np.float64(mt.H[z, 0]) - Hiter)
                    conv = (dW < options.ERRORW and dP < options.ERRORP and dH < options.ERRORH
                            and bool(np.all(np.asarray(dWv) < options.ERRORW))
                            and bool(np.all(np.asarray(dHv) < options.ERRORH)))
                    if conv:
                        break
                    elif itr == MAXITER:
                        timestepconverged = False
                        self.STATE = SolverState.SOLVEDNOTCONVERGED
                        break

                mt.MRM["TCOND"][z, :] = mt.RELAXTCOND(zi).ravel()
                mt.MRM["TEVAP"][z, :] = mt.RELAXTEVAP(zi).ravel()
                mt.MRM["TV"][z, :] = fluid[tIdx].T(mt.MRM["HV"][z, :]).ravel()

                trelax = mt.NEARWALLTRELAX(zi).ravel()
                HEQ = mt.HNEARWALLEQ(zi).ravel()
                HPSold = mp.NEARWALL["H"][z, :].copy()
                Hrate = (mt.LHGR(zi) / (np.float64(mt.RHO(zi)[0, 0]) * mt.ANEARWALL())).ravel()
                HF = fluid[tIdx].HF
                HG = fluid[tIdx].HG
                NW = mt.NEARWALL
                NW["TRELAX"][z, :] = trelax
                NW["W"][z, :] = mt.WNEARWALL(zi).ravel()
                NW["H"][z, :] = ((NW["H"][z - 1, :] * U + HPSold * (DZ / DT) + Hrate * DZ + HEQ * DZ / trelax)
                                 / (U + DZ / DT + DZ / trelax))
                if model.NEARWALLEQOAF:
                    if z == mt.OAFIDX():
                        NW["H"][z, :] = mt.HNEARWALLEQ(zi, True).ravel()
                NW["HFLUX"][z, :] = (-(HEQ - NW["H"][z, :]) * mt.WNEARWALL(zi).ravel() / U / trelax
                                     / geom.PERIM)
                NW["XEQ"][z, :] = (NW["H"][z, :] - HF) / (HG - HF)
                wbulk = np.float64(mt.W[z, 0]) - np.float64(np.sum(NW["W"][z, :]))
                hbulk = (np.float64(mt.W[z, 0]) * np.float64(mt.H[z, 0]) - np.float64(np.sum(NW["W"][z, :] * NW["H"][z, :]))) / wbulk
                NW["WBULK"][z, :] = wbulk
                NW["HBULK"][z, :] = hbulk
                NW["XBULK"][z, :] = (hbulk - HF) / (HG - HF)

                parts = mt.DPPARTS(UPold, MCTold, zi)
                mt.DP["Grav"][z, 0] = -np.float64(parts["GRAV"][0, 0])
                mt.DP["Wall"][z, 0] = -np.float64(parts["WALL"][0, 0])
                mt.DP["Acc_z"][z, 0] = -np.float64(parts["ACCZ"][0, 0])
                mt.DP["Acc_t"][z, 0] = -np.float64(parts["ACCT"][0, 0])
                mt.DP["Acc_s"][z, 0] = -np.float64(parts["ACCS"][0, 0])
                mt.DP["K"][z, 0] = -np.float64(parts["K"][0, 0])
                mt.DP["Tot"][z, 0] = -np.float64(parts["TOT"][0, 0])

                Uz = np.float64(mt.U(zi)[0, 0])
                UPz = np.float64(mt.UP(zi)[0, 0])
                UPm = np.float64(mt.UP(np.array([z - 1]))[0, 0])
                mt.MDER["U_z"][z, 0] = Uz * (UPz - UPm) / DZ
                mt.MDER["U_t"][z, 0] = (UPz - np.float64(UPold[0, 0])) / DT
                mt.MDER["U"][z, 0] = mt.MDER["U_z"][z, 0] + mt.MDER["U_t"][z, 0]
                mt.MDER["H_z"][z, 0] = Uz * (np.float64(mt.H[z, 0]) - np.float64(mt.H[z - 1, 0])) / DZ
                mt.MDER["H_t"][z, 0] = (np.float64(mt.H[z, 0]) - Hold) / DT
                mt.MDER["H"][z, 0] = mt.MDER["H_z"][z, 0] + mt.MDER["H_t"][z, 0]

                mt.ITR["N"][z, 0] = itr
                mt.ITR["DW"][z, 0] = dW
                mt.ITR["DP"][z, 0] = dP
                mt.ITR["DH"][z, 0] = dH
                mt.ITR["DWV"][z, :nwall] = dWv
                mt.ITR["DHV"][z, :nwall] = dHv

            for f in ["Grav", "Wall", "Acc_z", "Acc_t", "Acc_s", "K", "Tot"]:
                mt.DPSUM[f] = np.cumsum(mt.DP[f], axis=0)

            N = mt.ITR["N"].ravel()
            maxN = N.max()
            maxzIdx = int(np.argmax(N)) + 1
            maxDW = np.nanmax(mt.ITR["DW"])
            maxDP = np.nanmax(mt.ITR["DP"])
            maxDH = np.nanmax(mt.ITR["DH"])
            maxDWv = np.nanmax(mt.ITR["DWV"])
            maxDHv = np.nanmax(mt.ITR["DHV"])
            if MRMmodel:
                self.log("\tmax point iter = %3d in node %3d, max errors: W = %.7f [kg/s], Wv = %.7f [kg/s], P = %.5f [Pa], H = %.5f [J/kg], Hv = %.5f [J/kg]                    \r",
                         int(maxN), maxzIdx, maxDW, maxDWv, maxDP, maxDH, maxDHv)
            else:
                self.log("\tmax point iter = %3d in node %3d, max errors: W = %.7f [kg/s], P = %.5f [Pa], H = %.5f [J/kg]                    \r",
                         int(maxN), maxzIdx, maxDW, maxDP, maxDH)

            timeDW = np.nanmax(np.abs(mt.W - mp.W))
            timeDP = np.nanmax(np.abs(mt.P - mp.P))
            timeDH = np.nanmax(np.abs(mt.H - mp.H))
            timeDWv = np.nanmax(np.abs(mt.MRM["WV"] - mp.MRM["WV"]))
            timeDHv = np.nanmax(np.abs(mt.MRM["HV"] - mp.MRM["HV"]))

            if solveINIT:
                if (timeDW < options.SSCONVW and timeDP < options.SSCONVP and timeDH < options.SSCONVH
                        and timeDWv < options.SSCONVW and timeDHv < options.SSCONVH):
                    if not timestepconverged:
                        self.warning("Temporal convergence reached, but point convergence criteria was not reached in the final pseudo-time step")
                    self.STATE = SolverState.INITIALSTEPCONVERGED
                    if MRMmodel:
                        self.log("\n\t\tSTEADY-STATE CONVERGED            max errors: W = %.7f [kg/s], Wv = %.7f [kg/s], P = %.5f [Pa], H = %.5f [J/kg], Hv = %.5f [J/kg]\r",
                                 timeDW, timeDWv, timeDP, timeDH, timeDHv)
                    else:
                        self.log("\n\t\tSTEADY-STATE CONVERGED            max errors: W = %.7f [kg/s], P = %.5f [Pa], H = %.5f [J/kg]\r",
                                 timeDW, timeDP, timeDH)
                    self.mixtureInit = self.mixtureInit[: tIdx + 1]
                    self.mixtureInit[-1].copyFlowProperties(self.mixture[0])
                    break
                elif tIdx < len(mix) - 1:
                    self.mixtureInit[tIdx].copyFlowProperties(self.mixtureInit[tIdx + 1])
                else:
                    self.STATE = SolverState.INITIALSTEPNOTCONVERGED
                    if MRMmodel:
                        self.log("\n\t\tSTEADY-STATE FAILED TO CONVERGE   max errors: W = %.7f [kg/s], Wv = %.7f [kg/s], P = %.5f [Pa], H = %.5f [J/kg], Hv = %.5f [J/kg]\r",
                                 timeDW, timeDWv, timeDP, timeDH, timeDHv)
                    else:
                        self.log("\n\t\tSTEADY-STATE FAILED TO CONVERGE   max errors: W = %.7f [kg/s], P = %.5f [Pa], H = %.5f [J/kg]\r",
                                 timeDW, timeDP, timeDH)
                    self.mixtureInit[-1].copyFlowProperties(self.mixture[0])

        self.log("\n")
        self.log("Elapsed time: %0.2f sec\n", _time.time() - t0)
