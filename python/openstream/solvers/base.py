"""Ports of ``AbstractSolver``, ``AbstractField``, ``SolverState`` and ``SolverMode``."""

from __future__ import annotations

import copy as _copy
import enum
import pickle
from pathlib import Path

import numpy as np

from .. import input_enums as E


class SolverState(enum.IntEnum):
    UNSOLVED = 0
    SOLVEDCONVERGED = 1
    SOLVEDNOTCONVERGED = 2
    INITIALSTEPCONVERGED = 3
    INITIALSTEPNOTCONVERGED = 4
    INITIALIZED = 5  # referenced by ObstructionSolver.initializeSolver (not defined in MATLAB)


class SolverMode(enum.IntEnum):
    NEW = 0
    CONTINUE = 1
    SUBSET = 2

    @classmethod
    def parse(cls, v):
        if isinstance(v, cls):
            return v
        return cls[str(v).upper()]


def CreateITR(NZ, fields=("N", "DW", "DU")):
    return {f: np.zeros((int(NZ), 1)) for f in fields}


def copy_struct(d):
    """Value copy of a MATLAB struct (dict of numpy arrays)."""
    return {k: (v.copy() if isinstance(v, np.ndarray) else _copy.deepcopy(v)) for k, v in d.items()}


def _linear_rest_assign(dst, src):
    """Copy all but the inlet values (port of ``AbstractField.copyRest``).

    Axial arrays (more than one row) keep their first row, for every wall:
    ``dst(2:end,:) = src(2:end,:)``. Row vectors and scalars use
    ``dst(2:end) = src(2:end)``.
    """
    dst = np.array(dst, copy=True)
    src = np.asarray(src)
    if dst.ndim == 2 and dst.shape[0] > 1:
        dst[1:, :] = src[1:dst.shape[0], :dst.shape[1]]
        return dst
    flat_d = dst.reshape(-1, order="F").copy()
    flat_s = src.reshape(-1, order="F")
    n = flat_d.size
    flat_d[1:] = flat_s[1:n]
    return flat_d.reshape(dst.shape, order="F")


class AbstractSolver:
    """Base class for all solvers."""

    def __init__(self, inputSet):
        solverName = self._package_name()
        if solverName.lower() == "obstruction":
            solverName = "ThreeField"
        self.inputSet = inputSet.applySolverDependentProps(solverName)
        self.STATE = SolverState.UNSOLVED
        self.SOLVERMODE = SolverMode.NEW

    @classmethod
    def _package_name(cls):
        # e.g. openstream.solvers.mixture.mixture_solver -> Mixture
        mapping = {"MixtureSolver": "Mixture", "TwoFluidSolver": "TwoFluid", "ThreeFieldSolver": "ThreeField",
                   "FourFieldSolver": "FourField", "ObstructionSolver": "Obstruction"}
        return mapping.get(cls.__name__, cls.__name__)

    def log(self, fmt, *args):
        self.inputSet.session.log.log(fmt, *args)

    def warning(self, *args):
        self.inputSet.session.log.warning(*args)

    def solverName(self):
        return type(self).__name__

    def save(self, name=None, showpath=True):
        session = self.inputSet.session
        d = Path(session.directory)
        if not d.is_dir():
            raise FileNotFoundError(
                f"OpenSTREAM:AbstractSolver:DirectoryDoesNotExist Directory {d} does not exist. "
                "Check Session.log.LOGMODE. Try session.makeSessionDirectory()")
        out = d / f"{session.name}_{self.solverName()}.pkl"
        with open(out, "wb") as f:
            pickle.dump({name or self.solverName(): self}, f)
        if showpath:
            print(f"\nOutput file saved to {out}\n")
        return out

    def copy(self):
        new = _copy.copy(self)
        return new

    # --- plotting (see openstream.plotting.solver_plots) -----------------
    def plotz(self, tIdx=None, **opts):
        """Axial distributions. ``tIdx`` is 0-based. Options mirror MATLAB plotz."""
        from ..plotting.solver_plots import plotz
        return plotz(self, tIdx, **opts)

    def plott(self, zIdx=None, **opts):
        """Time distributions at axial node ``zIdx`` (0-based, default last node)."""
        from ..plotting.solver_plots import plott
        return plott(self, zIdx, **opts)

    def plotzt(self, **opts):
        """Space-time distributions."""
        from ..plotting.solver_plots import plotzt
        return plotzt(self, **opts)

    @staticmethod
    def CreateITR(NZ, ITRFields=("N", "DW", "DU")):
        return CreateITR(NZ, ITRFields)


class AbstractField:
    """Base class for fields (mixture, liquid/vapor fields, film, drop, ...)."""

    flowProperties = ("W", "U", "H", "ITR")
    # attributes that are shared handles (not copied by value on copy())
    _HANDLE_ATTRS = ("inputSet", "fluid", "mix", "mixFull", "solver", "liquid", "vapor", "film")

    def copy(self):
        """MATLAB ``copy`` (matlab.mixin.Copyable): value-copy arrays/structs, share handles."""
        new = self.__class__.__new__(self.__class__)
        for k, v in self.__dict__.items():
            if k in self._HANDLE_ATTRS:
                new.__dict__[k] = v
            elif isinstance(v, np.ndarray):
                new.__dict__[k] = v.copy()
            elif isinstance(v, dict):
                new.__dict__[k] = copy_struct(v)
            elif isinstance(v, list):
                new.__dict__[k] = list(v)
            else:
                new.__dict__[k] = v
        new._post_copy()
        return new

    def _post_copy(self):
        pass

    # --- property get/set used by copyFlowProperties -------------------------
    def _getprop(self, name):
        return getattr(self, name)

    def _setprop(self, name, value):
        setattr(self, name, value)

    def copyFlowProperties(self, targets, copyMode="rest"):
        if not isinstance(targets, (list, tuple)):
            targets = [targets]
        for tgt in targets:
            if copyMode in ("full", "rest"):
                if np.size(self.Z) != np.size(tgt.Z) or np.any(np.asarray(self.Z) != np.asarray(tgt.Z)):
                    raise ValueError(f"AbstractFieldError:copyFlowPropertiesError Source and target objects "
                                     f"({type(self).__name__}) have mismatched spatial meshes")
            for name in self.flowProperties:
                srcv = self._getprop(name)
                tgtv = tgt._getprop(name)
                if copyMode == "full":
                    tgt._setprop(name, copy_struct(srcv) if isinstance(srcv, dict) else np.array(srcv, copy=True))
                elif copyMode == "rest":
                    if isinstance(tgtv, dict):
                        newd = copy_struct(tgtv)
                        for f in tgtv:
                            newd[f] = _linear_rest_assign(tgtv[f], srcv[f])
                        tgt._setprop(name, newd)
                    else:
                        tgt._setprop(name, _linear_rest_assign(tgtv, srcv))
                elif copyMode == "continue":
                    self._copy_continue(tgt, name, srcv, tgtv)

    def _copy_continue(self, tgt, name, srcv, tgtv):
        """``copyMode="continue"``: last node of source -> first node of target."""
        if isinstance(tgtv, dict):
            newd = copy_struct(tgtv)
            for f in tgtv:
                a = np.array(newd[f], copy=True)
                s = np.asarray(srcv[f])
                a.reshape(-1, order="F")[0] if False else None
                fa = a.reshape(-1, order="F")
                fa[0] = s.reshape(-1, order="F")[-1]
                newd[f] = fa.reshape(a.shape, order="F")
            tgt._setprop(name, newd)
            return
        src2 = np.atleast_2d(np.asarray(srcv, dtype=float))
        tgt2 = np.array(np.atleast_2d(np.asarray(tgtv, dtype=float)), copy=True)
        if src2.ndim == 2 and tgt2.ndim == 2 and tgt2.shape[1] != src2.shape[1]:
            targetVal = self._split_wall_value(tgt, name, src2)
            tgt2[0, :] = targetVal
            tgt._setprop(name, tgt2)
        else:
            tgt2[0, :] = src2[-1, :]
            tgt._setprop(name, tgt2)

    def _split_wall_value(self, tgt, name, src2):
        """Obstruction wall split of the last-node value (see AbstractField.m)."""
        from .three_field.fields import Film

        obs = self.inputSet.obs
        wallID = obs.wallIndex
        obsPerim = obs.DIAMETER
        wallPerim = self.inputSet.geometry.PERIM[wallID]
        wakeWidth = tgt.inputSet.geometry.PERIM[wallID + 1]
        perimRatio = obsPerim / wallPerim
        srcVal = src2[-1, :]
        before = srcVal[:wallID]
        after = srcVal[wallID + 1:]
        w = srcVal[wallID]
        if isinstance(self, Film):
            model = self.inputSet.model
            if name == "W":
                if model.OBSWSPLIT == E.OBSWSPLIT.COEFFICIENT:
                    massSplit = model.OBSWSPLITCOEF
                elif model.OBSWSPLIT == E.OBSWSPLIT.BASEFILM:
                    yplusBase = model.BASEYPLUS
                    baseThick = self.YPLUS2THICK(yplusBase)[-1, wallID]
                    thick = self.THICK()[-1, wallID]
                    eta = min(baseThick / thick, 1.0) if not np.isnan(baseThick / thick) else 1.0
                    if model.VELPROFILE == E.VELPROFILE.NUSSELT:
                        massSplit = (3 * eta ** 2 - eta ** 3) / 2
                    elif model.VELPROFILE == E.VELPROFILE.LINEAR:
                        massSplit = eta ** 2
                    else:
                        massSplit = eta
                wakeMassRatio = massSplit * perimRatio
                self._wakeMassRatio = wakeMassRatio
                ratios = np.array([1 - wakeMassRatio, wakeMassRatio])
                return np.concatenate([before, w * ratios, after])
            if name == "U":
                # NOTE: MATLAB reuses wakeMassRatio computed for 'W' in the same call
                wakeMassRatio = getattr(self, "_wakeMassRatio")
                q_ratio = wakeMassRatio * wallPerim / wakeWidth
                v_ratio = q_ratio ** 0.5
                return np.concatenate([before, w * np.array([1.0, v_ratio]), after])
        return np.concatenate([before, [w, w], after])
