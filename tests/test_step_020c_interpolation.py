"""Verify vendored reference JSON provenance, fail-loud checks, and log-linear u0 interpolation."""
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC_020C = importlib.util.spec_from_file_location(
    "step_020c", ROOT / "scripts/steps/step_020c_refined_estimator.py"
)
STEP_020C = importlib.util.module_from_spec(SPEC_020C)
SPEC_020C.loader.exec_module(STEP_020C)

SPEC_020L = importlib.util.spec_from_file_location(
    "step_020l", ROOT / "scripts/steps/step_020l_selection_window_inversion.py"
)
STEP_020L = importlib.util.module_from_spec(SPEC_020L)
SPEC_020L.loader.exec_module(STEP_020L)

EXPECTED_REFERENCE_SHA256 = {
    "step_56_embedded_two_branch.json": "e5f0961aff8ce6b1c69a4b3a83367bf77bec341fa8fd67dfa954a1edc948524d",
    "step_59_two_center.json": "1b9a6fd42e19a01ddca548696cae4803897e2aff98491a2b765f0ee1197e42af",
    "step_32_embedded_propagator.json": "499280410a95f4f4a4d307ccdb2aa6c70789a06f0c20d0616aad09c80902e92b",
    "step_020_embedded_derived_u0.json": "64ed573c6668fe7f505dfb2937ebde2ecc81af3631bd43488407de5b8eff664e",
    "step_020bef_pair_profiles.json": "e77e936c8056ab3809c78a09a1c88dfcc37edb0c74f71f5229c29dce9c9f4558",
}


@pytest.mark.parametrize("filename,expected_sha", sorted(EXPECTED_REFERENCE_SHA256.items()))
def test_vendored_reference_files_exist_and_match_sha256(filename, expected_sha):
    ref_path = ROOT / "data/reference" / filename
    assert ref_path.exists(), f"Vendored {filename} must exist in data/reference/"
    actual_sha = hashlib.sha256(ref_path.read_bytes()).hexdigest()
    assert actual_sha == expected_sha


def test_step_020l_pair_stack_populates_high_u0_nodes_and_fails_loud(tmp_path, monkeypatch):
    stack = STEP_020L.load_pair_stack()
    us = sorted(stack.keys())
    assert any(abs(u - 0.57) < 1e-6 for u in us), f"Expected 0.57 in pair stack, got {us}"
    assert any(u > 0.70 for u in us), f"Expected >=0.72 node in pair stack, got {us}"

    monkeypatch.setattr(STEP_020L, "REF_DIR", str(tmp_path))
    with pytest.raises(FileNotFoundError):
        STEP_020L.load_pair_stack()


def test_step_017_requires_step_32_reference(tmp_path, monkeypatch):
    spec17 = importlib.util.spec_from_file_location(
        "step_017", ROOT / "scripts/steps/step_017_radius_law_estimator_check.py"
    )
    step17 = importlib.util.module_from_spec(spec17)
    spec17.loader.exec_module(step17)
    monkeypatch.setattr(step17, "PROJECT_ROOT", str(tmp_path))
    with pytest.raises(FileNotFoundError):
        step17.run()


def test_perp_profile_stack_interpolates_log_linearly_in_u0():
    ref_path = ROOT / "data/reference/step_56_embedded_two_branch.json"
    tb = json.loads(ref_path.read_text(encoding="utf-8"))["two_branch"]
    y_perp_at, xr, us = STEP_020C.perp_profile_stack()

    assert list(us) == [0.12, 0.15, 0.3, 0.57, 0.721, 1.1]

    # Exact match at u0 = 0.15 and u0 = 0.30 grid nodes
    f_015 = STEP_020C.mk_interp(tb["0.15"]["s_over_rstar"], tb["0.15"]["y_emb_perp"])
    f_030 = STEP_020C.mk_interp(tb["0.3"]["s_over_rstar"], tb["0.3"]["y_emb_perp"])
    test_x = np.array([0.02, 0.1, 0.5, 1.0, 2.5, 6.0, 12.0])
    np.testing.assert_allclose(y_perp_at(test_x, 0.15), f_015(test_x), rtol=1e-13)
    np.testing.assert_allclose(y_perp_at(test_x, 0.30), f_030(test_x), rtol=1e-13)

    # Monotone decrease with higher ambient shear u0 between 0.15 and 0.30 at u0_derived
    u0_der = STEP_020C.U0_DERIVED
    assert 0.15 < u0_der < 0.30
    y_der = y_perp_at(test_x, u0_der)
    assert np.all(y_der < f_015(test_x))
    assert np.all(y_der > f_030(test_x))


def test_no_external_tep_repo_paths_in_scripts():
    scripts_dir = ROOT / "scripts"
    for py_file in scripts_dir.rglob("*.py"):
        text = py_file.read_text(encoding="utf-8")
        assert '"..", "..", "..", "TEP"' not in text, f"External ../TEP path in {py_file}"
        assert "../TEP/" not in text, f"External ../TEP/ path in {py_file}"
