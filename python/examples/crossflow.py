"""Port of sandbox/CrossFlowTest_default.m (multi-wall crossflow, three-field)."""
import matplotlib.pyplot as plt
from _paths import INPUTS, OUT, SHOW

from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.three_field import ThreeFieldSolver

inputSet = InputSet(
    modelFilePath=INPUTS / "models.inp", modelID="TUTORIAL1",
    optionsFilePath=INPUTS / "options.inp", optionsID="DEFAULT",
    geometryFilePath=INPUTS / "geom.inp", geometryID="CROSSFLOWTEST",
    bcFilePath=INPUTS / "crossflowtest.inp",
    sessionParentDir=OUT, overwriteSessionFiles=True, LOGMODE="BOTH")

mixSolver = MixtureSolver(inputSet)
mixSolver.solve()
tfSolver = ThreeFieldSolver(inputSet, mixSolver)
tfSolver.solve()
tfSolver.plotz(display="FWE")
if SHOW:
    plt.show()
else:
    OUT.mkdir(parents=True, exist_ok=True)
    for n in plt.get_fignums():
        plt.figure(n).savefig(OUT / f"crossflow_{n}.png")
