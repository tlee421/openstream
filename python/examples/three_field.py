"""Port of sandbox/ThreeFieldTest_default.m.

The MATLAB script uses bc_Regime3_c.inp, which fails in MATLAB and Python alike
(inconsistent WPOWER size). This example uses the MFVAL pre-obstruction case instead.
"""
import matplotlib.pyplot as plt
from _paths import INPUTS, OUT, SHOW

from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.three_field import ThreeFieldSolver

inputSet = InputSet(
    modelFilePath=INPUTS / "models.inp", modelID="MFVALS",
    optionsFilePath=INPUTS / "options.inp", optionsID="DEFAULT",
    geometryFilePath=INPUTS / "geom.inp", geometryID="MFVAL_pre_obs",
    bcFilePath=INPUTS / "bc_mfval_pre_obs.inp",
    sessionParentDir=OUT, overwriteSessionFiles=True, LOGMODE="BOTH")

mixSolver = MixtureSolver(inputSet)
mixSolver.initializeSolver()
mixSolver.solve()

tfSolver = ThreeFieldSolver(inputSet, mixSolver)   # plotted at its initialization state, as in MATLAB
tfSolver.plotz(display="W")
tfSolver.plotz(display="U")
if SHOW:
    plt.show()
else:
    OUT.mkdir(parents=True, exist_ok=True)
    for n in plt.get_fignums():
        plt.figure(n).savefig(OUT / f"three_field_{n}.png")
