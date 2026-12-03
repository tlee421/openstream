"""Smoke test: generate all plots for the tutorial-1 solvers and the obstruction case (PNG output)."""
import pathlib, sys, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from openstream import InputSet
from openstream.solvers.mixture import MixtureSolver
from openstream.solvers.two_fluid import TwoFluidSolver
from openstream.solvers.three_field import ThreeFieldSolver
from openstream.solvers.four_field import FourFieldSolver
from openstream.solvers.obstruction import ObstructionSolver
out = HERE / "out" / "plots"; out.mkdir(parents=True, exist_ok=True)
inp = HERE.parent.parent / "inputs"
def save(obj, name):
    objs = obj if isinstance(obj, list) else [obj]
    for i, o in enumerate(objs):
        if o is None: continue
        if isinstance(o, list):
            save(o, f"{name}_{i}"); continue
        fig = getattr(o, "fig", o)
        fig.savefig(out / f"{name}_{i}.png", dpi=70)
    plt.close("all")
iset = InputSet(modelFilePath=inp/"models.inp", modelID="TUTORIAL1", optionsFilePath=inp/"options.inp", optionsID="DEFAULT",
                geometryFilePath=inp/"geom.inp", geometryID="TUTORIAL1", bcFilePath=inp/"tutorial2_transient.inp", LOGMODE="NONE")
m = MixtureSolver(iset); m.solve()
save(m.plotz(display="ALL"), "mix_plotz_all")
save(m.plotz(0, display="ALL", nearWall=True), "mix_plotz_t0")
save(m.plotz(None, display="VR", solveMode="NULL"), "mix_plotz_null")
save(m.plott(display="ALL"), "mix_plott")
save(m.plotzt(display=["H", "VR"]), "mix_plotzt")
for cls, nm in [(TwoFluidSolver, "twf"), (ThreeFieldSolver, "tf"), (FourFieldSolver, "ff")]:
    t0 = time.time(); s = cls(iset, m); s.solve(); print(nm, "solved", round(time.time()-t0, 1))
    save(s.plotz(0, display="ALL"), f"{nm}_plotz_all")
    save(s.plotz(display=["W", "U"]), f"{nm}_plotz_anim")
    save(s.plott(display=["W", "U"]), f"{nm}_plott")
    save(s.plotzt(display=["W"]), f"{nm}_plotzt")
iso = InputSet(modelFilePath=inp/"models.inp", modelID="MFVALS", optionsFilePath=inp/"options.inp", optionsID="OBS",
               geometryFilePath=inp/"geom.inp", geometryID="MFVAL_obs", bcFilePath=inp/"bc_mfval_obs.inp",
               obsFilePath=inp/"obstruction.inp", obsIDs="LARGEOBS", LOGMODE="NONE")
o = ObstructionSolver(iso, "THREEFIELD"); o.solve(); o.solveWallHT()
save(o.plotz(display=["W", "WL", "U", "THICK"]), "obs_plotz")
save(o.plotWallTemperature(), "obs_walltemp")
print("plots written to", out, len(list(out.glob('*.png'))))
