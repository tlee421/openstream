"""Port of sandbox/ObsTest_default.m (two-track obstruction solver + wall heat transfer)."""
import matplotlib.pyplot as plt
from _paths import INPUTS, OUT, SHOW

from openstream import InputSet
from openstream.solvers.obstruction import ObstructionSolver

inputSet = InputSet(
    modelFilePath=INPUTS / "models.inp", modelID="MFVALS",
    optionsFilePath=INPUTS / "options.inp", optionsID="OBS",
    geometryFilePath=INPUTS / "geom.inp", geometryID="MFVAL_obs",
    bcFilePath=INPUTS / "bc_mfval_obs.inp",
    obsFilePath=INPUTS / "obstruction.inp", obsIDs="LARGEOBS",
    sessionParentDir=OUT, overwriteSessionFiles=True, LOGMODE="BOTH")

obsSolver = ObstructionSolver(inputSet, "THREEFIELD")
obsSolver.solve()
obsSolver.solveWallHT()
obsSolver.plotz(display="WL")          # three tracks merged
obsSolver.plotWallTemperature()
if SHOW:
    plt.show()
else:
    OUT.mkdir(parents=True, exist_ok=True)
    for n in plt.get_fignums():
        plt.figure(n).savefig(OUT / f"obstruction_{n}.png")
