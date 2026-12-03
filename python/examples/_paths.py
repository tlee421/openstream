import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]   # openstream repository root
sys.path.insert(0, str(ROOT / "python"))
INPUTS = ROOT / "inputs"
OUT = ROOT / "python" / "examples" / "outputs"
SHOW = "--no-show" not in sys.argv
