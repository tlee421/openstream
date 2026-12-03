import pathlib
import sys

PY = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PY))
sys.path.insert(0, str(PY / "validation"))
