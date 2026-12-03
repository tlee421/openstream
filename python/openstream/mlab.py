"""MATLAB-compatibility helpers used throughout the OpenSTREAM Python port.

The MATLAB code base relies on a number of MATLAB built-in behaviours
(column vectors, ``interp1`` extrapolation rules, ``fminbnd``, ``colon``
round-off handling, ``if`` on arrays, ...).  To keep the Python port
numerically faithful, these behaviours are reproduced here.

Conventions used in the port
----------------------------
* Axial (column) vectors are stored as 2-D arrays of shape ``(n, 1)`` and
  per-wall row vectors as ``(1, nwall)``, so that numpy broadcasting matches
  MATLAB implicit expansion exactly.
* Axial indices (``zIdx``) are 0-based integer numpy arrays.  Methods accept
  ``None`` (all nodes), a Python ``int`` or an array of indices.
"""

from __future__ import annotations

import math
import re
from typing import Callable

import numpy as np

EPS = np.finfo(float).eps


# ---------------------------------------------------------------------------
# Shapes and indices
# ---------------------------------------------------------------------------

def col(x) -> np.ndarray:
    """Return ``x`` as a 2-D float column array (n, 1)."""
    a = np.asarray(x, dtype=float)
    return a.reshape(-1, 1)


def row(x) -> np.ndarray:
    """Return ``x`` as a 2-D float row array (1, n)."""
    a = np.asarray(x, dtype=float)
    return a.reshape(1, -1)


_ARANGE_CACHE: dict = {}


def idx(z, n: int) -> np.ndarray:
    """Normalise an axial index argument to a 1-D 0-based int array.

    Hot path: integer numpy arrays are returned unchanged; the "all nodes"
    range is cached (read-only).
    """
    if type(z) is np.ndarray:
        k = z.dtype.kind
        if k == "i" or k == "u":
            return z if z.ndim == 1 else z.ravel()
        if k == "b":
            return np.flatnonzero(z.ravel())
        return z.astype(int).ravel()
    if z is None:
        a = _ARANGE_CACHE.get(n)
        if a is None:
            a = np.arange(n)
            a.setflags(write=False)
            _ARANGE_CACHE[n] = a
        return a
    if isinstance(z, (int, np.integer)):
        return np.array([int(z)])
    a = np.asarray(z)
    if a.dtype == bool:
        return np.flatnonzero(a.ravel())
    return a.astype(int).ravel()


def scalar(x) -> float:
    """Convert a (1,1)/(1,)/scalar array into a Python float."""
    a = np.asarray(x, dtype=float)
    if a.size != 1:
        raise ValueError(f"Expected a scalar, got shape {a.shape}")
    return float(a.reshape(-1)[0])


def mtrue(x) -> bool:
    """MATLAB ``if`` semantics: true when non-empty and all elements non-zero."""
    a = np.asarray(x)
    if a.size == 0:
        return False
    return bool(np.all(a))


def mmax_all(x) -> float:
    a = np.asarray(x, dtype=float)
    if a.size == 0:
        return np.nan
    with np.errstate(invalid="ignore"):
        return float(np.nanmax(a)) if not np.all(np.isnan(a)) else np.nan


def colon(a: float, step: float, b: float) -> np.ndarray:
    """MATLAB ``a:step:b`` (port of colonop: symmetric construction from both ends)."""
    a = float(a); step = float(step); b = float(b)
    if step == 0 or (step > 0 and a > b) or (step < 0 and a < b):
        return np.zeros(0)
    tol = 2.0 * EPS * max(abs(a), abs(b)) / abs(step)
    n = int(math.floor((b - a) / step + tol))
    bp = a + n * step
    out = np.empty(n + 1)
    k = np.arange(0, n // 2 + 1)
    out[k] = a + k * step
    out[n - k] = bp - k * step
    if n % 2 == 0:
        out[n // 2] = (a + bp) / 2
    return out


# ---------------------------------------------------------------------------
# Interpolation
# ---------------------------------------------------------------------------

def _interp1_vec(x, y, xi, method, extrap):
    """1-D interpolation of a single column y (len(x),) at points xi (any shape).

    extrap: None -> NaN outside, 'extrap' -> extrapolate, float -> fill value.
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    xi = np.asarray(xi, dtype=float)
    shape = xi.shape
    xq = xi.ravel()
    n = x.size

    # MATLAB sorts x if it is not monotonically increasing
    if n > 1 and np.any(np.diff(x) < 0):
        order = np.argsort(x, kind="stable")
        x = x[order]
        y = y[order]

    out = np.full(xq.shape, np.nan)
    if n == 0:
        return out.reshape(shape)
    if n == 1:
        # MATLAB errors; return the single value where xi == x
        out[xq == x[0]] = y[0]
        return out.reshape(shape)

    inside = (xq >= x[0]) & (xq <= x[-1])
    method = method.lower()

    if method == "linear":
        # interval index k such that x[k] <= xq < x[k+1]
        k = np.clip(np.searchsorted(x, xq, side="right") - 1, 0, n - 2)
        h = x[k + 1] - x[k]
        s = (xq - x[k]) / h
        vals = y[k] + s * (y[k + 1] - y[k])
        # exact matches at the last node
        vals = np.where(xq == x[-1], y[-1], vals)
        if extrap == "extrap":
            out = vals
        else:
            out[inside] = vals[inside]
    elif method in ("next", "previous", "nearest"):
        if method == "next":
            k = np.searchsorted(x, xq, side="left")
            k = np.clip(k, 0, n - 1)
            vals = y[k]
        elif method == "previous":
            k = np.searchsorted(x, xq, side="right") - 1
            k = np.clip(k, 0, n - 1)
            vals = y[k]
        else:
            k = np.clip(np.searchsorted(x, xq, side="right") - 1, 0, n - 2)
            mid = 0.5 * (x[k] + x[k + 1])
            kk = np.where(xq >= mid, k + 1, k)
            vals = y[kk]
        out[inside] = vals[inside]
        if extrap == "extrap":
            # MATLAB: 'next'/'previous' extrapolate with NaN beyond the side
            # where no next/previous point exists; 'nearest' uses end values.
            if method == "nearest":
                out[xq < x[0]] = y[0]
                out[xq > x[-1]] = y[-1]
            elif method == "next":
                out[xq < x[0]] = y[0]
            elif method == "previous":
                out[xq > x[-1]] = y[-1]
    elif method in ("pchip", "cubic", "spline", "makima"):
        from scipy.interpolate import PchipInterpolator, CubicSpline, Akima1DInterpolator
        if method in ("pchip", "cubic"):
            f = PchipInterpolator(x, y, extrapolate=True)
        elif method == "spline":
            f = CubicSpline(x, y, bc_type="not-a-knot", extrapolate=True)
        else:
            f = Akima1DInterpolator(x, y, method="makima")
        vals = f(xq)
        if extrap == "extrap" or method in ("spline", "pchip", "cubic", "makima") and extrap is None and False:
            out = vals
        else:
            out[inside] = vals[inside]
            if method in ("spline", "pchip", "cubic", "makima") and extrap is None:
                # MATLAB extrapolates by default for these methods
                out = vals
    else:
        raise ValueError(f"interp1 method {method!r} not supported")

    if extrap is not None and extrap != "extrap":
        out = np.where(inside, out, float(extrap))
    return out.reshape(shape)


def interp1(x, y, xi, method: str = "linear", extrap=None):
    """MATLAB ``interp1`` for vector or column-matrix ``y``.

    * If ``y`` is a vector, the output has the shape of ``xi`` (MATLAB returns
      a column for column ``xi``).
    * If ``y`` is a matrix with ``len(x)`` rows (or an N-D array), each column
      is interpolated; the output has shape ``(len(xi),) + y.shape[1:]``.
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float)
    xi_arr = np.asarray(xi, dtype=float)
    if y.ndim == 1 or (y.ndim == 2 and 1 in y.shape and y.size == x.size):
        yv = y.ravel()
        res = _interp1_vec(x, yv, xi_arr, method, extrap)
        # MATLAB: vector y and vector xi -> output oriented like xi
        return res
    # matrix y: rows correspond to x
    if y.shape[0] != x.size:
        raise ValueError("interp1: y rows must match x length")
    xq = xi_arr.ravel()
    trailing = y.shape[1:]
    y2 = y.reshape(x.size, -1, order="F")
    out = np.empty((xq.size, y2.shape[1]))
    for j in range(y2.shape[1]):
        out[:, j] = _interp1_vec(x, y2[:, j], xq, method, extrap)
    return out.reshape((xq.size,) + trailing, order="F")


# ---------------------------------------------------------------------------
# Optimisation
# ---------------------------------------------------------------------------

def fminbnd(fun: Callable[[float], float], ax: float, bx: float,
            tolx: float = 1e-4, maxfun: int = 500, maxiter: int = 500):
    """Port of MATLAB ``fminbnd`` (golden section + parabolic interpolation)."""
    seps = math.sqrt(EPS)
    c = 0.5 * (3.0 - math.sqrt(5.0))
    a, b = float(ax), float(bx)
    v = a + c * (b - a)
    w = v
    xf = v
    d = 0.0
    e = 0.0
    x = xf
    fx = float(fun(x))
    num = 1
    fv = fx
    fw = fx
    xm = 0.5 * (a + b)
    tol1 = seps * abs(xf) + tolx / 3.0
    tol2 = 2.0 * tol1
    itr = 0
    while abs(xf - xm) > (tol2 - 0.5 * (b - a)):
        gs = 1
        # Is a parabolic fit possible?
        if abs(e) > tol1:
            gs = 0
            r = (xf - w) * (fx - fv)
            q = (xf - v) * (fx - fw)
            p = (xf - v) * q - (xf - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            r = e
            e = d
            # Is the parabola acceptable?
            if (abs(p) < abs(0.5 * q * r)) and (p > q * (a - xf)) and (p < q * (b - xf)):
                d = p / q
                x = xf + d
                # f must not be evaluated too close to ax or bx
                if ((x - a) < tol2) or ((b - x) < tol2):
                    si = math.copysign(1.0, xm - xf) if (xm - xf) != 0 else 1.0
                    d = tol1 * si
            else:
                gs = 1
        if gs:
            # golden section step
            if xf >= xm:
                e = a - xf
            else:
                e = b - xf
            d = c * e
        # the function must not be evaluated too close to xf
        si = math.copysign(1.0, d) if d != 0 else 1.0
        x = xf + si * max(abs(d), tol1)
        fu = float(fun(x))
        num += 1
        itr += 1
        # update a, b, v, w, x, xm, tol1, tol2
        if fu <= fx:
            if x >= xf:
                a = xf
            else:
                b = xf
            v = w
            fv = fw
            w = xf
            fw = fx
            xf = x
            fx = fu
        else:
            if x < xf:
                a = x
            else:
                b = x
            if (fu <= fw) or (w == xf):
                v = w
                fv = fw
                w = x
                fw = fu
            elif (fu <= fv) or (v == xf) or (v == w):
                v = x
                fv = fu
        xm = 0.5 * (a + b)
        tol1 = seps * abs(xf) + tolx / 3.0
        tol2 = 2.0 * tol1
        if num >= maxfun or itr >= maxiter:
            break
    return xf, fx


# ---------------------------------------------------------------------------
# MATLAB anonymous function strings
# ---------------------------------------------------------------------------

_MATLAB_FUNCS = {
    "exp": "np.exp", "log": "np.log", "log10": "np.log10", "sqrt": "np.sqrt",
    "sin": "np.sin", "cos": "np.cos", "tan": "np.tan", "abs": "np.abs",
    "tanh": "np.tanh", "sinh": "np.sinh", "cosh": "np.cosh", "max": "np.maximum",
    "min": "np.minimum", "pi": "np.pi", "atan": "np.arctan", "asin": "np.arcsin",
    "acos": "np.arccos", "floor": "np.floor", "ceil": "np.ceil", "round": "np.round",
    "sign": "np.sign", "heaviside": "np.heaviside",
}


class MatlabFunction:
    """A callable wrapping a MATLAB anonymous-function string, e.g. ``@(z) 1``.

    Simple element-wise expressions are translated to numpy.  The original
    string is kept for display/serialisation (``func2str``).
    """

    def __init__(self, text: str):
        self.text = str(text).strip()
        m = re.match(r"^@\s*\(([^)]*)\)\s*(.*)$", self.text, re.S)
        if not m:
            raise ValueError(f"Not a MATLAB anonymous function: {text!r}")
        self.args = [a.strip() for a in m.group(1).split(",") if a.strip()]
        expr = m.group(2).strip()
        py = expr.replace(".^", "**").replace("^", "**")
        py = py.replace(".*", "*").replace("./", "/").replace(".\\", "\\")
        py = py.replace("~=", "!=")

        def repl(mo):
            name = mo.group(0)
            return _MATLAB_FUNCS.get(name, name)

        py = re.sub(r"\b[A-Za-z_]\w*\b", repl, py)
        self.pyexpr = py
        self._code = compile(py, "<matlab-fn>", "eval")

    def __call__(self, *vals):
        env = {"np": np}
        for name, v in zip(self.args, vals):
            env[name] = np.asarray(v, dtype=float) if not np.isscalar(v) else v
        return eval(self._code, {"__builtins__": {}}, env)  # noqa: S307 - validated input

    def __repr__(self):
        return self.text

    def __getstate__(self):
        return {"text": self.text}

    def __setstate__(self, state):
        self.__init__(state["text"])

    def __deepcopy__(self, memo):
        return MatlabFunction(self.text)

    def __eq__(self, other):
        return isinstance(other, MatlabFunction) and other.text == self.text

    def __hash__(self):
        return hash(self.text)


def ensure_2d(x, like_col=True):
    a = np.asarray(x, dtype=float)
    if a.ndim == 0:
        return a.reshape(1, 1)
    if a.ndim == 1:
        return a.reshape(-1, 1) if like_col else a.reshape(1, -1)
    return a


def grow_assign(arr: np.ndarray, rows, values, fill=0.0) -> np.ndarray:
    """MATLAB ``arr(rows,:) = values`` with automatic growth.

    ``arr`` and the returned array are 2-D.  Rows beyond the current size are
    created and filled with ``fill`` (MATLAB uses 0/false).
    """
    values = np.asarray(values)
    rows = np.asarray(rows, dtype=int).ravel()
    if values.ndim == 0:
        values = values.reshape(1, 1)
    elif values.ndim == 1:
        values = values.reshape(-1, 1) if values.size == rows.size else values.reshape(1, -1)
    ncol = max(arr.shape[1] if arr.ndim == 2 and arr.size else 0, values.shape[1])
    nrow = max(arr.shape[0] if arr.ndim == 2 and arr.size else 0, (rows.max() + 1) if rows.size else 0)
    if arr.ndim != 2 or arr.shape != (nrow, ncol):
        new = np.full((nrow, ncol), fill, dtype=np.result_type(arr.dtype if arr.size else values.dtype, values.dtype))
        if arr.size:
            a2 = arr.reshape(arr.shape[0], -1) if arr.ndim == 2 else arr.reshape(-1, 1)
            new[: a2.shape[0], : a2.shape[1]] = a2
        arr = new
    else:
        arr = arr.copy()
    if rows.size:
        arr[rows, :] = values if values.shape[0] == rows.size else np.broadcast_to(values, (rows.size, ncol))
    return arr
