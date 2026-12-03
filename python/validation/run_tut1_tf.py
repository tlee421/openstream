import sys, time, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from compare import load_ref, as_list, report
from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.three_field import ThreeFieldSolver
inp = HERE.parent.parent / "inputs"
t0 = time.time()
iset = InputSet(modelFilePath=inp/"models.inp", modelID="TUTORIAL1", optionsFilePath=inp/"options.inp", optionsID="DEFAULT",
                geometryFilePath=inp/"geom.inp", geometryID="TUTORIAL1", bcFilePath=inp/"bc_tutorial1.inp", LOGMODE="NONE")
m = MixtureSolver(iset); m.solve()
s = ThreeFieldSolver(iset, m); s.solve()
print("state", s.STATE.name, "time %.1f s" % (time.time()-t0), "ninit", len(s.filmInit))
ref = load_ref(HERE/"refs"/"tut1_tf.mat")
print("ref", ref.STATE, len(as_list(ref.filmInit)))
pairs = []
for lbl, pl, rl in [("film", s.film, ref.film), ("filmInit", s.filmInit, ref.filmInit)]:
    for i, (f, r) in enumerate(zip(pl, as_list(rl))):
        for k in ["W", "U", "WL", "THICK", "HFLUX", "MEVAP"]:
            a = getattr(f, k); a = a() if callable(a) else a
            pairs.append((f"{lbl}[{i}].{k}", a, getattr(r, k)))
for lbl, pl, rl in [("drop", s.drop, ref.drop), ("dropInit", s.dropInit, ref.dropInit)]:
    for i, (d, r) in enumerate(zip(pl, as_list(rl))):
        for k in ["W", "U"]:
            pairs.append((f"{lbl}[{i}].{k}", getattr(d, k), getattr(r, k)))
report("tut1 three-field", pairs)
