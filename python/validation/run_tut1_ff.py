import sys, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from compare import load_ref, as_list, report
from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.four_field import FourFieldSolver
inp = HERE.parent.parent / "inputs"
t0 = time.time()
iset = InputSet(modelFilePath=inp/"models.inp", modelID="TUTORIAL1", optionsFilePath=inp/"options.inp", optionsID="DEFAULT",
                geometryFilePath=inp/"geom.inp", geometryID="TUTORIAL1", bcFilePath=inp/"bc_tutorial1.inp", LOGMODE="NONE")
m = MixtureSolver(iset); m.solve()
s = FourFieldSolver(iset, m); s.solve()
ref = load_ref(HERE/"refs"/"tut1_ff.mat")
print("state", s.STATE.name, ref.STATE, "time %.1f s" % (time.time()-t0), "ninit", len(s.filmInit), len(as_list(ref.filmInit)))
pairs = []
for lbl, plist in [("film", s.film), ("filmInit", s.filmInit)]:
    for i, (f, r) in enumerate(zip(plist, as_list(getattr(ref, lbl)))):
        pairs.append((f"{lbl}[{i}].HFLUX", f.HFLUX, r.HFLUX))
        rb = as_list(getattr(ref, "base" if lbl == "film" else "baseInit"))[i]
        rw = as_list(getattr(ref, "wave" if lbl == "film" else "waveInit"))[i]
        for k in ["W", "U", "H"]:
            pairs.append((f"{lbl}[{i}].base.{k}", getattr(f.base, k), getattr(rb, k)))
        for k in ["W", "U", "FREQUENCY"]:
            pairs.append((f"{lbl}[{i}].wave.{k}", getattr(f.wave, k), getattr(rw, k)))
for lbl in ["drop", "dropInit"]:
    for i, (d, r) in enumerate(zip(getattr(s, lbl), as_list(getattr(ref, lbl)))):
        for k in ["W", "U"]:
            pairs.append((f"{lbl}[{i}].{k}", getattr(d, k), getattr(r, k)))
report("tut1 four-field", pairs)
