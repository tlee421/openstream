import sys, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from compare import load_ref, as_list, report
from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.two_fluid import TwoFluidSolver
inp = HERE.parent.parent / "inputs"
t0 = time.time()
iset = InputSet(modelFilePath=inp/"models.inp", modelID="TUTORIAL1", optionsFilePath=inp/"options.inp", optionsID="DEFAULT",
                geometryFilePath=inp/"geom.inp", geometryID="TUTORIAL1", bcFilePath=inp/"bc_tutorial1.inp", LOGMODE="NONE")
m = MixtureSolver(iset); m.solve()
s = TwoFluidSolver(iset, m); s.solve()
ref = load_ref(HERE/"refs"/"tut1_twf.mat")
print("state", s.STATE.name, ref.STATE, "time %.1f s" % (time.time()-t0), "ninit", len(s.liquidInit), len(as_list(ref.liquidInit)))
pairs = []
for lbl in ["liquid", "liquidInit", "vapor", "vaporInit"]:
    for i, (f, r) in enumerate(zip(getattr(s, lbl), as_list(getattr(ref, lbl)))):
        for k in ["W", "U", "H"]:
            pairs.append((f"{lbl}[{i}].{k}", getattr(f, k), getattr(r, k)))
report("tut1 two-fluid", pairs)
