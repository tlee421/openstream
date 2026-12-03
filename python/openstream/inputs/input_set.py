"""Port of ``+Inputs/InputSet.m``.

``InputSet`` is a MATLAB *value* class holding handle objects (model,
options, geometry, bc, obs, session).  Methods that "modify" an InputSet in
MATLAB return a new value; :meth:`copy` deep-copies the input objects but
shares the session handle, exactly like the MATLAB implementation.
"""

from __future__ import annotations

import copy as _copy
import os
from pathlib import Path

import numpy as np

from .. import input_enums as E
from ..mlab import interp1
from ..session import LogMode, Session
from .boundary_conditions import BoundaryConditions
from .model import Geometry, Model, Obstruction, Options


class InputSet:
    def __init__(self, modelFilePath="", modelID="", optionsFilePath="", optionsID="",
                 geometryFilePath="", geometryID="", bcFilePath="", obsFilePath="", obsIDs="",
                 LOGMODE=LogMode.LOGTOCONSOLEONLY, sessionName="", sessionDirName="",
                 sessionParentDir=None, overwriteSessionFiles=False, _empty=False):
        self.model = None
        self.options = None
        self.geometry = None
        self.bc = None
        self.obs = None
        self.session = Session()
        if _empty:
            return

        sessionName = sessionName or (Path(bcFilePath).stem if bcFilePath else "")
        sessionDirName = sessionDirName or f"{geometryID}-{modelID}-{optionsID}"
        if sessionParentDir is None:
            sessionParentDir = os.getcwd()
        self.session = Session(name=sessionName, dirName=sessionDirName,
                               parentDir=sessionParentDir, overwriteFiles=overwriteSessionFiles)
        self.session.setupLog(LOGMODE)

        self.model = Model(modelFilePath, modelID)
        self.options = Options(optionsFilePath, optionsID)
        self.geometry = Geometry(geometryFilePath, geometryID)
        self.bc = BoundaryConditions.read(bcFilePath, self.geometry)
        if obsIDs and obsFilePath:
            self.obs = Obstruction(obsFilePath, obsIDs)

        for obj in [self.model, self.options, self.geometry] + list(self.bc or []) + ([self.obs] if self.obs else []):
            for w in getattr(obj, "warnings", []) or []:
                self.session.log.warning(w["warnID"], f"{w['msg']}\n")

    # --- value-class helpers -------------------------------------------------
    def _shallow(self):
        new = InputSet(_empty=True)
        new.model, new.options, new.geometry, new.bc, new.obs, new.session = (
            self.model, self.options, self.geometry, self.bc, self.obs, self.session)
        return new

    def copy(self):
        new = InputSet(_empty=True)
        new.model = self.model.copy() if self.model is not None else None
        new.options = self.options.copy() if self.options is not None else None
        new.geometry = self.geometry.copy() if self.geometry is not None else None
        new.bc = [b.copy() for b in self.bc] if self.bc is not None else None
        new.obs = self.obs.copy() if self.obs is not None else None
        new.session = self.session
        return new

    def __deepcopy__(self, memo):
        return self.copy()

    def applySolverDependentProps(self, solverName: str):
        new = self._shallow()
        new.model = self.model.applySolverDependentProperties(solverName)
        new.options = self.options.applySolverDependentProperties(solverName)
        new.geometry = self.geometry.applySolverDependentProperties(solverName)
        new.bc = [b.applySolverDependentProperties(solverName) for b in self.bc]
        return new

    # --- segmentation (obstruction solver) -------------------------------------
    def SplitByAxialPosition(self, axialPositions, segmentNumNodesOverride=None):
        from ..solvers.mixture.mixture_solver import MixtureSolver

        axialPositions = np.asarray(axialPositions, dtype=float).ravel()
        totalLength = self.geometry.LENGTH
        totalNumNodes = self.model.NNODES
        totalNumSegments = axialPositions.size - 1

        # 1-based node indices as in MATLAB (MATLAB round: half away from zero)
        v = (totalNumNodes - 1) / totalLength * axialPositions
        axialNodeIndicies = (np.sign(v) * np.floor(np.abs(v) + 0.5)).astype(int) + 1
        for i in range(totalNumSegments):
            if axialNodeIndicies[i] == axialNodeIndicies[i + 1]:
                if axialNodeIndicies[i + 1] < totalNumNodes:
                    axialNodeIndicies[i + 1] += 1

        segmentBoundIndicies = np.vstack([axialNodeIndicies[:-1],
                                          np.concatenate([axialNodeIndicies[1:-1], axialNodeIndicies[-1:]])])
        segmentNumNodes = np.diff(segmentBoundIndicies, axis=0).ravel() + 1

        mix = MixtureSolver(self)
        nodeLength = mix.DZ
        segmentLengths = nodeLength * (segmentNumNodes - 1)
        segmentNodeLengths = np.full(totalNumSegments, nodeLength)
        segmentNumNodes = segmentNumNodes.astype(float)

        if segmentNumNodesOverride is not None and len(segmentNumNodesOverride) > 0:
            ov = np.asarray(segmentNumNodesOverride, dtype=float).ravel()
            if ov.size != totalNumSegments:
                raise ValueError(f"INPUTSET:SegmentNumNodesError segmentNumNodesOverride must have one entry per segment ({totalNumSegments}).")
            for i in range(totalNumSegments):
                n = ov[i]
                if np.isnan(n) or n == 0:
                    continue
                if n < 2 or n != round(n):
                    raise ValueError(f"INPUTSET:SegmentNumNodesError Segment {i+1}: the number of nodes must be an integer of at least 2.")
                segmentNumNodes[i] = n
                segmentNodeLengths[i] = segmentLengths[i] / (n - 1)

        mixBC = mix.boundaryConditions
        perim = self.geometry.PERIM  # NOTE: MATLAB uses mix.inputSet.geometry (same values)
        perim = mix.inputSet.geometry.PERIM
        bcSteps = []
        for i in range(totalNumSegments):
            seg = dict(mixBC)
            HF = mixBC["HFLUX"]  # (NZ, NWALL, NTIME)
            full = np.arange(segmentBoundIndicies[0, i], segmentBoundIndicies[1, i] + 1)  # 1-based
            if int(segmentNumNodes[i]) == full.size:
                segHF = HF[full - 1, :, :]
            else:
                xq = np.linspace(full[0], full[-1], int(segmentNumNodes[i]))
                segHF = interp1(full.astype(float), HF[full - 1, :, :], xq)
            seg["HFLUX"] = segHF
            nl = segmentNodeLengths[i]
            POWER = np.sum(segHF * nl * perim.reshape(1, -1, 1), axis=(0, 1)).reshape(np.shape(mixBC["POWER"]))
            seg["POWER"] = POWER
            WPOWER = segHF * 0
            TIME = np.asarray(mixBC["TIME"]).ravel()
            for t in range(TIME.size):
                p = np.asarray(POWER).ravel()[t]
                if p == 0:
                    WPOWER[:, :, t] = segHF[:, :, t] * nl * perim.reshape(1, -1) * 0
                else:
                    WPOWER[:, :, t] = segHF[:, :, t] * nl * perim.reshape(1, -1) / p
            steps = []
            for t in range(TIME.size):
                b = BoundaryConditions()
                b.setProperty("TIME", float(TIME[t]))
                b.setProperty("PRESSURE", float(np.asarray(mixBC["PRESSURE"]).ravel()[t]))
                b.setProperty("HIN", float(np.asarray(mixBC["HIN"]).ravel()[t]))
                b.setProperty("MFLOW", float(np.asarray(mixBC["MFLOW"]).ravel()[t]))
                b.setProperty("POWER", float(np.asarray(POWER).ravel()[t]))
                b.setProperty("WMESH", nl * np.ones(int(segmentNumNodes[i])))
                if np.all(WPOWER[:, :, t] == 0):
                    WPOWER[:, :, t] = 1
                b.setProperty("WPOWER", WPOWER[:, :, t].copy())
                steps.append(b)
            bcSteps.append(steps)

        inputSets = []
        for i in range(totalNumSegments):
            s = self.copy()
            s.model.setProperty("NNODES", float(segmentNumNodes[i]))
            s.geometry.setProperty("LENGTH", float(segmentLengths[i]))
            s.bc = bcSteps[i]
            inputSets.append(s)
        return inputSets, segmentBoundIndicies, segmentNumNodes

    def SplitBySpanPosition(self, wallIdx, spanPositions, obsSolver=None):
        """Split wall ``wallIdx`` (0-based) into non-wake and wake tracks (in place)."""
        spanPositions = np.asarray(spanPositions, dtype=float).ravel()
        totalPerim = self.geometry.PERIM[wallIdx]
        if self.model.WAKEWIDTH == E.WAKEWIDTH.OBSWIDTH:
            wakeTrackPerim = spanPositions[2] - spanPositions[1]
        elif self.model.WAKEWIDTH == E.WAKEWIDTH.LARGEOBS:
            film = obsSolver.solutionSets[0].solver.film[0]
            Re = film.RE()[-1, wallIdx]
            tau_i = np.abs(film.FVAPOR())[-1, wallIdx]
            tau_grav = np.abs(film.FGRAV())[-1, wallIdx]
            SWR = tau_i / tau_grav
            W_half = (1.475 * Re ** 0.085 * SWR ** 0.22) / 1000
            wakeTrackPerim = W_half * 2
        nonWakeTrackPerim = spanPositions[3] - wakeTrackPerim

        trackPerims = np.array([nonWakeTrackPerim, wakeTrackPerim])
        orig = self.geometry.PERIM
        originalNodeAreas = orig * self.geometry.LENGTH / (self.model.NNODES - 1)
        self.geometry.setProperty("PERIM", np.concatenate([orig[:wallIdx], trackPerims, orig[wallIdx + 1:]]))
        nodeAreas = self.geometry.PERIM * self.geometry.LENGTH / (self.model.NNODES - 1)
        for b in self.bc:
            WP = np.asarray(b.WPOWER, dtype=float)
            cur = WP.reshape(WP.shape[0], -1, order="F") if WP.ndim == 2 else WP.reshape(-1, 1)
            with np.errstate(invalid="ignore", divide="ignore"):
                HF = b.POWER * cur / np.sum(cur, axis=0, keepdims=True) / originalNodeAreas.reshape(1, -1)
            HF = np.where(np.isnan(HF), 0.0, HF)
            newHF = np.hstack([HF[:, : wallIdx + 1], HF[:, wallIdx: wallIdx + 1], HF[:, wallIdx + 1:]])
            b.setProperty("WPOWER", newHF * nodeAreas.reshape(1, -1))
        return self
