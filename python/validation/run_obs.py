import sys, time, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from compare import load_ref, as_list, report
from openstream import InputSet
from openstream.solvers.obstruction import ObstructionSolver
inp = HERE.parent.parent / "inputs"
t0 = time.time()
iset = InputSet(modelFilePath=inp/"models.inp", modelID="MFVALS", optionsFilePath=inp/"options.inp", optionsID="OBS",
                geometryFilePath=inp/"geom.inp", geometryID="MFVAL_obs", bcFilePath=inp/"bc_mfval_obs.inp",
                obsFilePath=inp/"obstruction.inp", obsIDs="LARGEOBS", LOGMODE="NONE")
s = ObstructionSolver(iset, "THREEFIELD")
s.solve()
t1 = time.time()
s.solveWallHT()
print("state", s.STATE.name, "solve %.1f s, wallHT %.1f s" % (t1-t0, time.time()-t1))
ref = load_ref(HERE/"refs"/"obs_mfval.mat")
pairs = [("axialBoundIndices", s.axialBoundIndices, ref.axialBoundIndices),
         ("spanBounds", s.spanBounds, ref.spanBounds)]
for i in range(3):
    seg = s.solutionSets[i].solver; r = getattr(ref, f"seg{i+1}")
    pairs.append((f"seg{i+1}.PERIM", s.solutionSets[i].inputSet.geometry.PERIM, getattr(ref, f"seg{i+1}_PERIM")))
    print(f"seg{i+1}", seg.STATE.name, r.STATE, len(seg.filmInit), len(as_list(r.filmInit)))
    for lbl, pl, rl in [("film", seg.film, r.film), ("filmInit", seg.filmInit, r.filmInit)]:
        for j, (f, rr) in enumerate(zip(pl, as_list(rl))):
            for k in ["W", "U", "THICK", "HFLUX"]:
                a = getattr(f, k); a = a() if callable(a) else a
                pairs.append((f"seg{i+1}.{lbl}[{j}].{k}", a, getattr(rr, k)))
    for j, (d, rr) in enumerate(zip(seg.drop, as_list(r.drop))):
        pairs.append((f"seg{i+1}.drop[{j}].W", d.W, rr.W))
ht = s.htSolution
for k in ["temperature", "centerTemp", "totalHtAmbient", "totalHtFlow", "xfull", "y"]:
    pairs.append((f"ht.{k}", ht[k], getattr(ref.ht, k)))
report("obstruction MFVAL", pairs)
