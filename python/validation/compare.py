"""Helpers to compare Python solver results with MATLAB reference .mat files."""
import numpy as np
from scipy.io import loadmat


def load_ref(path):
    return loadmat(path, squeeze_me=True, struct_as_record=False)["ref"]


def as_list(x):
    if isinstance(x, np.ndarray) and x.dtype == object:
        return list(x.ravel())
    return [x]


def relerr(a, b):
    a = np.asarray(a, dtype=float).ravel(order="F")
    b = np.asarray(b, dtype=float).ravel(order="F")
    if a.size != b.size:
        return f"size {a.size} vs {b.size}"
    ok = ~(np.isnan(a) & np.isnan(b))
    if not np.any(ok):
        return 0.0
    scale = np.maximum(np.nanmax(np.abs(b[ok])), 1e-30)
    return float(np.nanmax(np.abs(a[ok] - b[ok])) / scale)


def report(name, pairs, tol=1e-8):
    worst = 0.0
    bad = []
    for key, a, b in pairs:
        e = relerr(a, b)
        if isinstance(e, str) or e > tol:
            bad.append((key, e))
        if not isinstance(e, str):
            worst = max(worst, e)
    status = "PASS" if not bad else "FAIL"
    print(f"[{status}] {name}: worst normalized error {worst:.2e}")
    for k, e in bad[:15]:
        print(f"      {k}: {e}")
    return not bad
