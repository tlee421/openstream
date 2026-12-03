# OpenSTREAM Python port: notes

This folder is a Python port of the MATLAB OpenSTREAM code on branch
`feature/two-track-solver`. It aims for **numerical identity with MATLAB**:
same algorithms, same order of operations, same CoolProp calls. Known MATLAB
quirks are reproduced on purpose and marked `NOTE` in the code.

## Layout

| MATLAB | Python |
|---|---|
| `+CoolPropWrapper/CoolPropWrapper.m` | `openstream/coolprop_wrapper.py` |
| `+InputEnums/*.m` | `openstream/input_enums.py` (generated) |
| `+Inputs/*.m` | `openstream/inputs/` (`input.py`, `model.py`, `boundary_conditions.py`, `fluid_properties.py`, `input_set.py`, `props.py`) |
| `+Session/*.m` | `openstream/session.py` |
| `+Solvers/AbstractSolver.m`, `AbstractField.m`, `SolverState.m`, `SolverMode.m` | `openstream/solvers/base.py` |
| `+Solvers/AbstractFilm.m` | `openstream/solvers/abstract_film.py` |
| `+Solvers/+Mixture` | `openstream/solvers/mixture/` |
| `+Solvers/+TwoFluid` | `openstream/solvers/two_fluid/` |
| `+Solvers/+ThreeField` | `openstream/solvers/three_field/` |
| `+Solvers/+FourField` | `openstream/solvers/four_field/` |
| `+Solvers/+Obstruction` (incl. `+WallHT`) | `openstream/solvers/obstruction/` |
| `+Solvers/SolverPlotter.m` and the `plotz/plott/plotzt` methods | `openstream/plotting/` |
| MATLAB built-ins (`interp1`, `fminbnd`, `colon`, ...) | `openstream/mlab.py` |

## Conventions

- **Indices are 0-based.** `zIdx`, `tIdx`, `OAFIDX()` and so on are 0-based.
  Two exceptions keep their MATLAB values because they are data rather than
  Python indices: `axialBoundIndices` and `zIdx_offset` (the obstruction
  segmentation) stay 1-based, as MATLAB stores them. Wall indices from input
  files (`Obstruction.WALL`) are 1-based; `Obstruction.wallIndex` gives the
  0-based value.
- **Shapes follow MATLAB.** Axial vectors are `(NZ, 1)` arrays and per-wall
  arrays are `(NZ, NWALL)`, so numpy broadcasting matches MATLAB implicit
  expansion. Input row vectors (`PERIM`, `KLOC`, coefficient lists) are 1-D
  arrays, which broadcast like MATLAB row vectors.
- **Object arrays are lists.** `solver.mixture[t]`, `solver.film[t]`,
  `solver.fluid[t]` and `inputSet.bc[t]` are Python lists.
- **Methods, not properties.** MATLAB calls a method without arguments as
  `mix.XEQ`. In Python write `mix.XEQ()`. Stored arrays are attributes
  (`mix.W`, `film.U`, `mix.MRM["WV"]`). MATLAB structs are dicts.
- **Setters.** Assigning `mix.W` or `mix.H` (the full vector) recomputes the
  cached derived quantities, as `set.W`/`set.H` do in MATLAB. Use
  `mix.setW(z, value)` / `mix.setH(z, value)` for `mix.W(zIdx) = value`.
- **Handles vs values.** `copy()` follows `matlab.mixin.Copyable`: arrays
  and structs are copied, handle objects (`inputSet`, `fluid`, `mix`, ...)
  are shared. `InputSet` is a MATLAB value class; methods that "change" it
  return a new one, except `SplitBySpanPosition`, which (as in MATLAB)
  mutates the shared geometry and BC handles.
- **NaN.** MATLAB `min`/`max` ignore NaN, so the port uses `np.fmin`/`np.fmax`
  and `nanmax`. Division by zero gives Inf/NaN as in MATLAB (numpy errors
  are silenced on import).

## Validation

`validation/` holds the MATLAB-vs-Python comparison:

- `matlab/make_refs_core.m`, `matlab/make_refs_matrix.m`: produce MATLAB
  reference solutions (exported with `osx_export.m`).
- `cases.json`: 49 cases (tutorials 1 to 8 with steady and transient BCs, all
  four solver frameworks, multi-wall crossflow, MFVAL geometries, six
  obstruction variants, one input-error case). `tools/make_cases.py`
  regenerates it.
- `run_matrix.py`: runs the cases in Python in parallel and compares every
  exported array. Result: **49/49 pass** (`matrix_summary.txt`).

Agreement is usually 1e-14 to 1e-16 (normalized maximum difference) and
about 1e-10 for the obstruction cases (2-D wall conduction, sparse solve).
Two quantities get a looser tolerance:

- `TWALL` (1e-5): this post-processed wall temperature evaluates CoolProp
  `T(h)` at exactly the saturated-liquid enthalpy. The BICUBIC table has a
  0.83 mK jump there (two-phase versus liquid branch), and a 1e-9 J/kg
  round-off difference flips the branch. The solved fields agree to 1e-15;
  only this branch choice differs.
- Wall heat-transfer arrays (1e-6): sparse direct solve and sums of heat
  terms.

To reproduce (from the openstream repository root):

```
matlab -batch "cd python/validation/matlab; make_refs_matrix"
.venv-port/Scripts/python python/validation/run_matrix.py --workers 8
```

## Environment

- Python 3.14, numpy, scipy, matplotlib, CoolProp **8.0.0** (the version
  MATLAB uses through its Python interface; another version may give
  slightly different property tables).
- Install: `pip install -e python` (see `pyproject.toml`).

## MATLAB quirks reproduced (selection)

- `Input.applySolverDependentProperties` only processes the last
  solver-dependent property (`for i = length(...)`).
- `Mixture.HWALLPOSTCBT` tiles `Tbv` as `repmat(Tbv, NWALL)` (an n-by-n
  tiling), and the logical-mask assignment that follows uses column-major
  linear indexing.
- `Mixture.AFFNC` on a subset uses `zIdx + offset` while `AFDISTR` uses
  `zIdx + offset - 1`.
- `RELAXTCOND(zIdx)` and similar getters use linear indexing.
- `TwoFluid.Vapor.X` ignores its `zIdx` argument (`nargin < 3`).
- `TwoFluid.Liquid.REV` evaluates vapor properties at the liquid enthalpy.
- `TwoFluid` init copies (`liquidInit`) share the `Mixture` handle of time
  step 1.
- Four-field `Base`/`Wave` keep the mixture handle of the original film in
  the `filmInit` copies.
- Four-field `wave.ITR.DF` is created on the fly (the template has `DFW`).
- `ftoglass_ann_optim` builds internal-node `j` from `2:(M-1)` (correct only
  for `M = N`).
- `copyFlowProperties` "rest" copies `(2:end)` with linear indexing, so for
  multi-wall arrays only element (1,1) is preserved.
- SAHAZUBER, EPRI and other model branches follow the MATLAB evaluation order
  exactly (they read cached values computed earlier in the same update).

## Behavioural differences (documented, intentional)

- Logging: `Session.Log` writes the same messages. MATLAB's `diary` is not
  emulated.
- `solver.save()` writes a pickle (`.pkl`) instead of a `.mat` file.
- Plots use matplotlib: one figure per wall. Animations (several time steps)
  use a frame slider instead of MATLAB UI buttons. `plott` and `plotzt` reuse
  the `plotz` tables, so every `plotz` quantity is available in time and
  space-time plots.
- Error messages keep the MATLAB identifiers as text prefixes.

## Performance

The port is roughly 1x to 3x the MATLAB run time (mixture and three-field
close to MATLAB, four-field about 3x). The dominant cost is per-node Python
overhead in the field methods. The solver loops are deliberately left as in
MATLAB to keep identical results.

## Tests and examples

- `tests/`: `pytest python/tests` runs unit checks of the MATLAB built-in
  ports and 7 fast matrix cases against the MATLAB references (about 1 min).
  `OPENSTREAM_FULL=1` runs all 49 cases.
- `examples/`: ports of `sandbox/ThreeFieldTest_default.m`,
  `CrossFlowTest_default.m` and `ObsTest_default.m`. Add `--no-show` to save
  PNGs to `examples/outputs/` instead of opening windows. The three-field
  example uses the MFVAL pre-obstruction inputs, because the original
  `bc_Regime3_c.inp` fails in MATLAB too (inconsistent WPOWER size).
