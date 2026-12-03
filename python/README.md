# OpenSTREAM (Python port)

Python port of the MATLAB OpenSTREAM solvers (branch `feature/two-track-solver`):
mixture, two-fluid, three-field, four-field and obstruction (two-track)
solvers, with the same input files and the same results as MATLAB (see
[PORTING_NOTES.md](PORTING_NOTES.md) for the validation).

## Install

```
python -m venv .venv
.venv/Scripts/pip install -e python        # from the openstream repository root
```

CoolProp is pinned to 8.0.0, the version used by MATLAB's Python interface.

## Quick start

```python
from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.three_field import ThreeFieldSolver

inputSet = InputSet(
    modelFilePath="inputs/models.inp", modelID="TUTORIAL1",
    optionsFilePath="inputs/options.inp", optionsID="DEFAULT",
    geometryFilePath="inputs/geom.inp", geometryID="TUTORIAL1",
    bcFilePath="inputs/bc_tutorial1.inp", LOGMODE="LOGTOCONSOLEONLY")

mix = MixtureSolver(inputSet)
mix.solve()
print(mix.STATE.name, mix.mixture[0].X()[-1, 0])     # outlet vapor quality

tf = ThreeFieldSolver(inputSet, mix)
tf.solve()
tf.plotz(display=["W", "U"], show=True)
```

Obstruction (two-track) solver:

```python
from openstream.solvers.obstruction import ObstructionSolver

inputSet = InputSet(modelFilePath="inputs/models.inp", modelID="MFVALS",
                    optionsFilePath="inputs/options.inp", optionsID="OBS",
                    geometryFilePath="inputs/geom.inp", geometryID="MFVAL_obs",
                    bcFilePath="inputs/bc_mfval_obs.inp",
                    obsFilePath="inputs/obstruction.inp", obsIDs="LARGEOBS")
obs = ObstructionSolver(inputSet, "THREEFIELD")
obs.solve()
obs.solveWallHT()
obs.plotz(display="WL")
obs.plotWallTemperature(show=True)
```

Python indices are 0-based (`mix.plotz(0)` is the first time step). MATLAB
methods called without arguments are Python methods: `mix.XEQ()`,
`film.THICK()`. See PORTING_NOTES.md for all conventions.

## Examples and tests

- `examples/`: Python versions of the tutorials and sandbox scripts.
- `tests/`: pytest suite (fast checks plus MATLAB reference comparisons when
  the reference files exist).
- `validation/`: full MATLAB-vs-Python comparison (49 cases).
