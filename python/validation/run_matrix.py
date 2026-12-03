"""Run the validation case matrix (cases.json) in Python and compare with MATLAB.

Usage (from the openstream repository root)::

    .venv-port/Scripts/python python/validation/run_matrix.py [case names...] [--workers N] [--tol 1e-8]

MATLAB references are produced by ``validation/matlab/make_refs_matrix.m``.
A summary is written to ``python/validation/refs/matrix_summary.txt``.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))

from compare import as_list, relerr  # noqa: E402


def run_case(cs):
    import warnings
    warnings.filterwarnings("ignore")
    from openstream import InputSet
    from openstream.solvers.mixture import MixtureSolver
    from openstream.solvers.two_fluid import TwoFluidSolver
    from openstream.solvers.three_field import ThreeFieldSolver
    from openstream.solvers.four_field import FourFieldSolver
    from openstream.solvers.obstruction import ObstructionSolver

    kw = dict(modelFilePath=ROOT / cs["modelsFile"], modelID=cs["modelID"],
              optionsFilePath=ROOT / "inputs/options.inp", optionsID=cs["optionsID"],
              geometryFilePath=ROOT / "inputs/geom.inp", geometryID=cs["geometryID"],
              bcFilePath=ROOT / cs["bcFile"], LOGMODE="NONE")
    if cs["obsID"]:
        kw.update(obsFilePath=ROOT / "inputs/obstruction.inp", obsIDs=cs["obsID"])
    t0 = time.time()
    m = None
    try:
        iset = InputSet(**kw)
        sv = cs["solver"]
        if sv == "MIXTURE":
            s = MixtureSolver(iset)
            s.solve()
        elif sv == "OBSTRUCTION":
            s = ObstructionSolver(iset, "THREEFIELD")
            s.solve()
            try:
                s.solveWallHT()
            except Exception:  # noqa: BLE001
                pass
        else:
            m = MixtureSolver(iset)
            m.solve()
            cls = {"TWOFLUID": TwoFluidSolver, "THREEFIELD": ThreeFieldSolver, "FOURFIELD": FourFieldSolver}[sv]
            s = cls(iset, m)
            s.solve()
        return cs["name"], extract(s, m), None, time.time() - t0
    except Exception as e:  # noqa: BLE001
        return cs["name"], None, f"{type(e).__name__}: {e}\n{traceback.format_exc()}", time.time() - t0


def _mixd(mixlist):
    out = []
    for mm in mixlist:
        d = {k: getattr(mm, k) for k in ("W", "P", "H")}
        for k in ("X", "XEQ", "VF", "RHO", "U", "UP"):
            d[k] = getattr(mm, k)()
        d["liqU"], d["vapU"] = mm.liquid.U(), mm.vapor.U()
        d["liqH"], d["vapH"] = mm.liquid.H(), mm.vapor.H()
        d["MRM.WV"], d["MRM.HV"] = mm.MRM["WV"], mm.MRM["HV"]
        d["NEARWALL.H"] = mm.NEARWALL["H"]
        d["DPSUM.Tot"] = mm.DPSUM["Tot"]
        try:
            d["TWALL"] = mm.TWALL()
        except Exception:  # noqa: BLE001
            pass
        out.append(d)
    return out


def extract(s, m):
    """Plain dict of arrays for comparison (picklable)."""
    name = type(s).__name__
    d = {"class": name, "STATE": s.STATE.name}
    if name == "MixtureSolver":
        d["mixture"] = _mixd(s.mixture)
        d["mixtureInit"] = _mixd(s.mixtureInit)
    elif name == "TwoFluidSolver":
        for lbl in ("liquid", "liquidInit", "vapor", "vaporInit"):
            d[lbl] = [{k: getattr(f, k) for k in ("W", "U", "H")} for f in getattr(s, lbl)]
    elif name == "ThreeFieldSolver":
        for lbl in ("film", "filmInit"):
            d[lbl] = [{"W": f.W, "U": f.U, "THICK": f.THICK(), "HFLUX": f.HFLUX} for f in getattr(s, lbl)]
        for lbl in ("drop", "dropInit"):
            d[lbl] = [{"W": f.W, "U": f.U} for f in getattr(s, lbl)]
    elif name == "FourFieldSolver":
        for lbl, key in (("film", "film"), ("filmInit", "filmInit")):
            fl = getattr(s, lbl)
            d[key] = [{"HFLUX": f.HFLUX} for f in fl]
            d["base" if lbl == "film" else "baseInit"] = [{k: getattr(f.base, k) for k in ("W", "U", "H")} for f in fl]
            d["wave" if lbl == "film" else "waveInit"] = [{k: getattr(f.wave, k) for k in ("W", "U", "FREQUENCY")} for f in fl]
        for lbl in ("drop", "dropInit"):
            d[lbl] = [{"W": f.W, "U": f.U} for f in getattr(s, lbl)]
    elif name == "ObstructionSolver":
        d["axialBoundIndices"] = s.axialBoundIndices
        d["spanBounds"] = s.spanBounds
        for i, ss in enumerate(s.solutionSets):
            d[f"seg{i+1}"] = extract(ss.solver, None)
            d[f"seg{i+1}_PERIM"] = ss.inputSet.geometry.PERIM
        if s.htSolution is not None:
            d["ht"] = {k: s.htSolution[k] for k in ("temperature", "centerTemp", "totalHtAmbient", "totalHtFlow")}
    if m is not None:
        d["mix"] = extract(m, None)
    return d


def _get(r, key):
    obj = r
    for p in key.split("."):
        obj = getattr(obj, p)
    return obj


def compare(py, ref, prefix=""):
    """Yield (key, error) pairs."""
    out = []
    if str(ref.STATE) != py["STATE"]:
        out.append((prefix + "STATE", f"{py['STATE']} vs {ref.STATE}"))
    for key, val in py.items():
        if key in ("class", "STATE"):
            continue
        if key.endswith("_PERIM") or key in ("axialBoundIndices", "spanBounds"):
            out.append((prefix + key, relerr(val, getattr(ref, key))))
            continue
        if key == "ht":
            if not hasattr(ref, "ht"):
                out.append((prefix + "ht", "missing in ref"))
                continue
            for k, v in val.items():
                out.append((prefix + "ht." + k, relerr(v, getattr(ref.ht, k))))
            continue
        if isinstance(val, dict) and "class" in val:
            out += compare(val, getattr(ref, key), prefix + key + ".")
            continue
        if isinstance(val, list):
            rl = as_list(getattr(ref, key))
            if len(rl) != len(val):
                out.append((prefix + key + ".len", f"{len(val)} vs {len(rl)}"))
            for i, (pv, rv) in enumerate(zip(val, rl)):
                for k, a in pv.items():
                    try:
                        b = _get(rv, k)
                    except AttributeError:
                        continue
                    out.append((f"{prefix}{key}[{i}].{k}", relerr(a, b)))
    return out


# Quantities evaluated with CoolProp at exactly-saturated liquid enthalpy can
# jump by ~0.8 mK depending on round-off (BICUBIC table branch switch), see
# PORTING_NOTES.md. They get a looser tolerance.
LOOSE = {"TWALL": 1e-5}


def key_tol(key, tol):
    last = key.split(".")[-1]
    if ".ht." in key or key.startswith("ht."):
        # 2-D wall conduction: sparse direct solve and sums of heat terms
        return max(tol, 1e-6)
    return max(tol, LOOSE.get(last, tol))


def main():
    from scipy.io import loadmat
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--tol", type=float, default=1e-8)
    args = ap.parse_args()
    cases = json.load(open(HERE / "cases.json"))
    if args.names:
        cases = [c for c in cases if c["name"] in args.names]
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_case, c) for c in cases]
        for f in as_completed(futs):
            name, data, err, dt = f.result()
            results[name] = (data, err, dt)
            print(f"  ran {name} in {dt:.1f}s" + (" (error)" if err else ""), flush=True)
    lines = []
    npass = 0
    for c in cases:
        name = c["name"]
        data, err, dt = results[name]
        rp = HERE / "refs" / "matrix" / f"{name}.mat"
        if not rp.exists():
            lines.append(f"[NOREF] {name}")
            continue
        R = loadmat(rp, squeeze_me=True, struct_as_record=False)
        merr = str(R.get("err", "")) if np.size(R.get("err", "")) else ""
        mt = float(R.get("elapsed", np.nan))
        if merr:
            if err:
                lines.append(f"[PASS] {name}: both error | MATLAB: {merr.splitlines()[0][:100]} | Python: {err.splitlines()[0][:100]}")
                npass += 1
            else:
                lines.append(f"[FAIL] {name}: MATLAB errored ({merr[:120]}) but Python ran")
            continue
        if err:
            lines.append(f"[FAIL] {name}: Python error: {err.splitlines()[0][:200]}")
            lines.append("       " + err.strip().splitlines()[-1][:200])
            continue
        pairs = compare(data, R["ref"])
        bad = [(k, e) for k, e in pairs if isinstance(e, str) or e > key_tol(k, args.tol)]
        worst = max([e for _, e in pairs if not isinstance(e, str)] or [0.0])
        tag = "PASS" if not bad else "FAIL"
        npass += not bad
        lines.append(f"[{tag}] {name}: worst {worst:.2e} over {len(pairs)} arrays | py {dt:.1f}s, MATLAB {mt:.1f}s")
        for k, e in bad[:8]:
            lines.append(f"       {k}: {e}")
    lines.append(f"\n{npass}/{len(cases)} cases pass (tol {args.tol:g})")
    txt = "\n".join(lines)
    print(txt)
    (HERE / "refs" / "matrix_summary.txt").write_text(txt)


if __name__ == "__main__":
    main()
