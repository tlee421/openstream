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
- `cases.json`: 51 cases (tutorials 1 to 8 with steady and transient BCs, all
  four solver frameworks, multi-wall crossflow, MFVAL geometries, seven
  obstruction variants, one input-error case). `tools/make_cases.py`
  regenerates it.
- `run_matrix.py`: runs the cases in Python in parallel and compares every
  exported array. Result: **51/51 pass** (`matrix_summary.txt`).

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

## MATLAB bugs fixed on this branch (MATLAB and Python alike)

These were found while porting. Each is fixed in both the MATLAB code and
the Python port on `port/python`, so the two still agree.

| Bug | Fix | Affects |
|---|---|---|
| `Input.applySolverDependentProperties` looped `for i = length(...)` (last property only) | `for i = 1:length(...)` | nothing yet: `VAPORFRIC` is the only solver-dependent property |
| Four-field `Film.EQUIL`, `Base.FWAVEMASS`, `Wave` (3 places) used `U(zIdx)` on `(NZ,NWALL)` arrays (wall 1 for every wall) | `U(zIdx,:)` | multi-wall four-field |
| `AbstractField.copyFlowProperties` "rest" and the four-field `Base.copyFlowProperties` override copied `(2:end)` linearly, overwriting the inlet row of walls 2..N | `AbstractField.copyRest`: `(2:end,:)` for axial arrays | multi-wall four-field (time steps, init) |
| `Mixture.AFFNC` on a non-resampled subset used `zIdx + offset` (one node downstream; `AFDISTR` and the resampled branch use `offset - 1`) | `zIdx + offset - 1` | direct `AFFNC` calls on a subset only (`AFDISTR` bypassed it) |
| `Mixture.HWALLPOSTCBT` tiled `Tbv` with `repmat(Tbv, NWALL)`; for twall-dependent `Tbv` every wall got wall 1's vapor temperature | `repmat(Tbv,1,NWALL)` if `Tbv` has one column | multi-wall post-CBT with twall-dependent models |
| TwoFluid `Liquid.REV` evaluated `RHOV`/`MUV` at the liquid enthalpy | `vapor.H` (as everywhere else) | `PROPERTIES = PSYSTEM` with superheated vapor |
| TwoFluid `Vapor.X` tested `nargin < 3`, ignoring `zIdx` | `nargin < 2` | none (cost only) |
| TwoFluid `Liquid.FLOWREGIME` preallocated `NZ` rows for `numel(zIdx)` masks | `zeros(numel(zIdx), NWALL)` | flow-regime plots of a node subset |
| `ftoglass_ann_optim` built internal-node rows `j` from `2:(M-1)` (correct only for `M = N`) | `j = repelem(2:(N-1), M-2)` | wall conduction with `MNODEHT ≠ NNODEHT` (`M > N` crashed with an index error) |

Cases `ff_crossflow` (four-field, 5 walls, 2 heated; 50 kW,
`validation/inputs/crossflow_ff.inp`) and `obs_meshrect` (wall mesh
125 x 41) were added to cover the multi-wall four-field and rectangular-mesh
fixes. All 49 earlier cases give bit-identical MATLAB results before and
after the fixes.

Note: with the original `crossflowtest.inp` power (87.5 kW) the four-field
wave layer dries out on the heated walls (U -> 1e-9 m/s) and the relaxed
wave-frequency equation becomes ill-conditioned: frequencies grow to ~1e48
and round-off is amplified ~1e13 per node, in MATLAB and Python alike. That
input is therefore not usable as a MATLAB-vs-Python comparison.

## MATLAB behaviour reproduced (selection)

- `RELAXTEVAP(zIdx)`, `RELAXTCOND(zIdx)`, `NEARWALLTRELAX(zIdx)` use linear
  indexing; harmless because the values are per node (same for every wall).
- `TwoFluid` init copies (`liquidInit`) share the `Mixture` handle of time
  step 1.
- Four-field `Base`/`Wave` keep the mixture handle of the original film in
  the `filmInit` copies.
- Four-field `wave.ITR.DF` is created on the fly (the template has `DFW`).
- `copyFlowProperties` "continue" scales `U` with the `wakeMassRatio`
  computed for `W` in the same call (relies on `W` preceding `U`).
- SAHAZUBER, EPRI and other model branches follow the MATLAB evaluation order
  exactly (they read cached values computed earlier in the same update).
- TwoFluid `INTNU = RANZMARSHALL` evaluates `PRANDTLV` at the liquid
  enthalpy (left as is; possibly intended as saturated-vapor properties).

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
  ports and 9 fast matrix cases against the MATLAB references (about 2 min).
  `OPENSTREAM_FULL=1` runs all 51 cases.
- `examples/`: ports of `sandbox/ThreeFieldTest_default.m`,
  `CrossFlowTest_default.m` and `ObsTest_default.m`. Add `--no-show` to save
  PNGs to `examples/outputs/` instead of opening windows. The three-field
  example uses the MFVAL pre-obstruction inputs, because the original
  `bc_Regime3_c.inp` fails in MATLAB too (inconsistent WPOWER size).
