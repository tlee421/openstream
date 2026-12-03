import sys, time, pathlib
import numpy as np
from scipy.io import loadmat
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
inp = HERE.parent.parent / "inputs"
t0 = time.time()
iset = InputSet(modelFilePath=inp/"models.inp", modelID="TUTORIAL1", optionsFilePath=inp/"options.inp", optionsID="DEFAULT",
                geometryFilePath=inp/"geom.inp", geometryID="TUTORIAL1", bcFilePath=inp/"bc_tutorial1.inp", LOGMODE="NONE")
s = MixtureSolver(iset)
s.solve()
print("state", s.STATE.name, "time %.1f s" % (time.time()-t0), "ninit", len(s.mixtureInit))
ref = loadmat(HERE/"refs"/"tut1_mix.mat", squeeze_me=True, struct_as_record=False)["ref"]
print("ref state", ref.STATE, "ninit", np.size(ref.mixtureInit))
m = s.mixture[0]; r = ref.mixture if not hasattr(ref.mixture, '__len__') else ref.mixture[0]
for k in ["W","P","H","X","XEQ","VF","RHO","U","UP"]:
    a = getattr(m, k); a = a() if callable(a) else a
    b = getattr(r, k)
    print(f"{k:5s} max rel err {np.max(np.abs(a.ravel()-np.ravel(b))/np.maximum(np.abs(np.ravel(b)),1e-30)):.3e}")
