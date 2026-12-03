"""MATLAB-reference regression tests over validation/cases.json.

Fast cases run by default. Set OPENSTREAM_FULL=1 to run all 49 cases.
Cases without a MATLAB reference (validation/refs/matrix/<name>.mat, made by
validation/matlab/make_refs_matrix.m) are skipped.
"""
import json
import os
import pathlib

import numpy as np
import pytest

from run_matrix import HERE, compare, key_tol, run_case

CASES = json.load(open(HERE / "cases.json"))
FAST = {"mix_T1", "mix_T2A_tr", "mix_T8A", "twf_T3A", "tf_T4A", "tf_crossflow", "mix_crossflow",
        "ff_crossflow", "obs_meshrect"}
SELECTED = CASES if os.environ.get("OPENSTREAM_FULL") else [c for c in CASES if c["name"] in FAST]


@pytest.mark.parametrize("cs", SELECTED, ids=[c["name"] for c in SELECTED])
def test_case_matches_matlab(cs):
    from scipy.io import loadmat
    rp = HERE / "refs" / "matrix" / f"{cs['name']}.mat"
    if not rp.exists():
        pytest.skip("no MATLAB reference")
    R = loadmat(rp, squeeze_me=True, struct_as_record=False)
    merr = str(R.get("err", "")) if np.size(R.get("err", "")) else ""
    _, data, err, _ = run_case(cs)
    if merr:
        assert err, "MATLAB errored but Python ran"
        return
    assert err is None, err
    bad = [(k, e) for k, e in compare(data, R["ref"]) if isinstance(e, str) or e > key_tol(k, 1e-8)]
    assert not bad, bad[:8]
