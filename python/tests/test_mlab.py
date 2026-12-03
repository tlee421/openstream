"""Unit checks of the MATLAB built-in ports (values verified in MATLAB R2025a)."""
import numpy as np

from openstream import mlab


def test_colon_endpoints_and_length():
    v = mlab.colon(0, 0.1, 1)
    assert v.size == 11
    assert v[0] == 0 and v[-1] == 1
    assert mlab.colon(1, 0, 5).size == 0
    assert np.array_equal(mlab.colon(5, -2, 0), [5, 3, 1])


def test_interp1_next_extrapolates_nan():
    x = np.array([0.0, 1.0, 2.0]); y = np.array([10.0, 20.0, 30.0])
    out = mlab.interp1(x, y, np.array([0.5, 2.5]), "next")
    assert out[0] == 20 and np.isnan(out[1])


def test_fminbnd_quadratic():
    xm, fv = mlab.fminbnd(lambda x: (x - 0.3) ** 2, 0.0, 1.0)[:2]
    assert abs(xm - 0.3) < 1e-4 and fv < 1e-8
