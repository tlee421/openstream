"""Port of ``+Solvers/+Obstruction`` (ObstructionSolver, SolutionSet).

The obstructed channel is split axially into three segments (pre-obstruction,
along the obstruction, post-obstruction).  The post-obstruction segment is
further split spanwise into a free-stream track and a wake track.
"""

from __future__ import annotations

import numpy as np

from ... import input_enums as E
from ..base import AbstractSolver, SolverMode, SolverState
from ..mixture.mixture_solver import MixtureSolver
from .wall_ht import ftoglass_ann_optim


class SolutionSet:
    def __init__(self, solutionType="NONOBS", inputSet=None, axialBounds=None):
        if solutionType not in ("OBS", "NONOBS"):
            raise ValueError("solutionType must be 'OBS' or 'NONOBS'")
        self.solutionType = solutionType
        self.inputSet = inputSet
        if axialBounds is not None:
            self.axialStartPosition = float(np.min(axialBounds))
            self.axialEndPosition = float(np.max(axialBounds))
        self.solver = None

    def setSolver(self, solver):
        self.solver = solver


def _solver_class(solverType):
    st = E.SOLVER.parse(solverType)
    if st == E.SOLVER.MIXTURE:
        return MixtureSolver
    if st == E.SOLVER.THREEFIELD:
        from ..three_field import ThreeFieldSolver
        return ThreeFieldSolver
    if st == E.SOLVER.FOURFIELD:
        from ..four_field import FourFieldSolver
        return FourFieldSolver
    if st == E.SOLVER.TWOFLUID:
        from ..two_fluid import TwoFluidSolver
        return TwoFluidSolver
    raise ValueError("SOLVER:invalidSolver Solver type not recognized")


class ObstructionSolver(AbstractSolver):
    def __init__(self, inputSet, solverType):
        super().__init__(inputSet)
        if inputSet.obs is None:
            raise ValueError("MIXTURESOLVER:NoObstructionError No obstructions are in the inputSet")
        self.NZ = 0
        self.NTIME = 0
        self.TIME = np.zeros((1, 1))
        self.DT = 0.0
        self.Z = np.ones((1, 1))
        self.DZ = 0.0
        self.fluid = None
        self.boundaryConditions = None
        self.solutionSets = []
        self.htSolution = None
        self.originalInputset = inputSet
        obs = inputSet.obs
        wallPerim = self.inputSet.geometry.PERIM[obs.wallIndex]
        axialBounds, spanBounds = obs.placeObsOnWall(self.inputSet.geometry.LENGTH, wallPerim)
        self.axialBounds = np.concatenate([[0.0], axialBounds, [self.inputSet.geometry.LENGTH]])
        self.spanBounds = np.concatenate([[0.0], spanBounds, [wallPerim]])
        override = [0, 0, self.inputSet.model.NNODESWAKE]
        sets, self.axialBoundIndices, self.segmentNumNodes = self.inputSet.SplitByAxialPosition(self.axialBounds, override)
        self.inputSet = sets  # list of three InputSets (MATLAB stores an InputSet array)
        self.solverType = E.SOLVER.parse(solverType)

    def initializeSolver(self):
        self.STATE = SolverState.INITIALIZED

    def solve(self):
        mixUn = MixtureSolver(self.originalInputset)
        mixUn.solve()
        Solver = _solver_class(self.solverType)
        abi = self.axialBoundIndices  # 1-based, shape (2, 3)

        # 1. Before the obstruction
        self.solutionSets = [SolutionSet("NONOBS", self.inputSet[0], self.axialBounds[0:2])]
        mix1 = mixUn.subset(abi[0, 0], abi[1, 0] - abi[0, 0] + 1, inputSet=self.inputSet[0])
        print(self.solverType.solverPath())
        step1 = Solver(self.inputSet[0], mix1)
        step1.solve()
        self.solutionSets[0].setSolver(step1)

        # 2. Along the obstruction
        for b in self.inputSet[1].bc:
            b.setProperty("PRESSURE", float(step1.mixSolver.mixture[0].P[-1, 0]))
            b.setProperty("HIN", float(step1.mixSolver.mixture[0].H[-1, 0]))
        self.solutionSets.append(SolutionSet("OBS", self.inputSet[1], self.axialBounds[1:3]))
        mix2 = mixUn.subset(abi[0, 1], abi[1, 1] - abi[0, 1] + 1, inputSet=self.inputSet[1])
        if self.solverType != E.SOLVER.MIXTURE:
            step2 = Solver(self.inputSet[1], mix2, solverMode=SolverMode.CONTINUE, prevSolution=step1)
            step2.solve()
        else:
            raise RuntimeError("MIXTURE obstruction solver: MATLAB leaves stepSolver(2) undefined here")
        self.solutionSets[1].setSolver(step2)

        # 3. After the obstruction: split into free-stream and wake tracks
        obs = self.originalInputset.obs
        self.inputSet[-1].SplitBySpanPosition(obs.wallIndex, self.spanBounds, self)
        for b in self.inputSet[2].bc:
            b.setProperty("PRESSURE", float(step2.mixSolver.mixture[0].P[-1, 0]))
            b.setProperty("HIN", float(step2.mixSolver.mixture[0].H[-1, 0]))
        self.solutionSets.append(SolutionSet("NONOBS", self.inputSet[2], self.axialBounds[2:4]))
        mix3 = mixUn.subset(abi[0, 2], abi[1, 2] - abi[0, 2] + 1, inputSet=self.inputSet[2],
                            numNodes=self.segmentNumNodes[2])
        if self.solverType != E.SOLVER.MIXTURE:
            step3 = Solver(self.inputSet[2], mix3, solverMode=SolverMode.CONTINUE, prevSolution=step2)
            step3.solve()
        else:
            step3 = mix3
        self.solutionSets[2].setSolver(step3)

        # 4. Convergence checks
        self.STATE = SolverState.SOLVEDCONVERGED
        for ss in self.solutionSets:
            if ss.solver.STATE in (SolverState.SOLVEDCONVERGED, SolverState.INITIALSTEPCONVERGED):
                continue
            self.STATE = SolverState.SOLVEDNOTCONVERGED
        if self.STATE == SolverState.SOLVEDCONVERGED:
            print("------------------------------------------- Obstruction Solver Converged -------------------------------------------")
        else:
            print("------------------------------------------- Obstruction Solver Failed to Converge -------------------------------------------")

    # ------------------------------------------------------------------
    def solveWallHT(self):
        if self.STATE != SolverState.SOLVEDCONVERGED:
            raise RuntimeError("Obstruction solver not converged, aborting wall heat transfer calculation")
        obs = self.originalInputset.obs
        model = self.inputSet[2].model
        solver = self.solutionSets[2].solver
        iwake = self.solutionSets[2].inputSet
        wallIdx = obs.wallIndex
        nwall = iwake.geometry.NWALL
        numZ = solver.NZ
        length = iwake.geometry.LENGTH
        W = model.WWALL / 2
        th = model.WALLTHICK
        k_wall = model.KWALL
        T_amb = model.TAMB
        T_sat = solver.fluid[0].TSAT
        M = int(model.MNODEHT)
        N = int(model.NNODEHT)

        w_dry = self.DRYWAKEW()
        dry = np.tile((w_dry != 0).reshape(-1, 1), (1, nwall))
        film = solver.film[0]
        htc_free = film.HTC()[:, wallIdx]
        htc_wake = film.HTCWAKE(dry)[:, wallIdx + 1]
        htc_amb = 4.53
        w_free = np.zeros(numZ)
        mdry = dry[:, 1]
        w_free[mdry] = -w_dry.ravel()[mdry] + 2 * W
        w_free[~mdry] = 2 * W - iwake.geometry.PERIM[wallIdx + 1]
        qarr = film.HFLUX
        T_full = np.zeros((2 * M, N, numZ))
        T_center = np.zeros(numZ)
        q_bot_total = np.zeros(numZ)
        q_bot = np.zeros((2 * M, numZ))
        q_top = np.zeros((2 * M, numZ))
        q_top_total = np.zeros(numZ)
        x_full = y = None
        for i in range(numZ):
            q = float(np.mean(qarr[i, :]))
            res = ftoglass_ann_optim(M, N, W, th, k_wall, length, q, w_free[i], htc_wake[i], htc_free[i],
                                     htc_amb, T_sat, T_amb)
            x_full, y, T_full[:, :, i], T_center[i], q_bot[:, i], q_bot_total[i], q_top[:, i], q_top_total[i] = res[:8]
        self.htSolution = {"xfull": x_full, "y": y, "temperature": T_full, "centerTemp": T_center,
                           "htAmbient": q_bot, "totalHtAmbient": q_bot_total, "htFlow": q_top,
                           "totalHtFlow": q_top_total}
        return self.htSolution

    def DRYWAKEW(self, z=None):
        model = self.inputSet[2].model
        solver = self.solutionSets[2].solver
        iwake = self.solutionSets[2].inputSet
        obs = self.originalInputset.obs
        z = np.arange(solver.NZ) if z is None else np.atleast_1d(z)
        wallIdx = obs.wallIndex
        film = solver.film[0]
        if model.DRYWAKEWIDTH == E.DRYWAKEWIDTH.EMPIRICAL:
            m_dot = film.W
            m_ini = m_dot[0, wallIdx + 1]
            w_wake = iwake.geometry.PERIM[wallIdx + 1]
            hfg = solver.fluid[0].HFG
            hflux = film.HFLUX[z, wallIdx + 1]
            Zs = np.asarray(solver.Z).ravel()
            L_obs = Zs[z] - Zs[0]
            Bo = hflux * w_wake * L_obs / (m_ini * hfg)
            f = -5 + 0.0058 * Bo + (6.3325 * Bo ** 1.6617) / (0.1719 ** 1.6617 + Bo ** 1.6617)
            return w_wake * np.fmax(0, f)
        WL = film.WL()
        WL_wake = WL[:, wallIdx + 1]
        w_wake = iwake.geometry.PERIM[wallIdx + 1]
        return w_wake * (WL_wake < model.WLDRY).astype(float)
