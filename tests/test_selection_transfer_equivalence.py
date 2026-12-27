"""Check the fast interpolation coefficients against the reference transfer."""
import importlib.util
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "wb_joint", ROOT / "scripts/steps/step_020p_joint_forward_model.py"
)
STEP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(STEP)


def test_transfer_coefficients_match_reference_at_and_between_nodes():
    nodes = np.array([1000., 4000., 16000.])
    slow = np.array([1., 0.95, 0.8])
    fast = np.array([0.9, 0.6, 0.1])
    sep = np.array([100., 1000., 2000., 4000., 9000., 16000., 30000.])
    velocity = np.array([0.5, 1., 1.4, 1.67, 2., 4., 8.])
    a0, b0, a1, b1, t = STEP.transfer_coefficients(sep, slow, fast, nodes)
    fraction = np.maximum((velocity - STEP.V_SLOW) / (STEP.V_FAST - STEP.V_SLOW), 0)
    actual = (1 - t) * np.clip(a0 + b0 * fraction, 0, 1) + t * np.clip(a1 + b1 * fraction, 0, 1)
    np.testing.assert_allclose(actual, STEP.transfer(velocity, sep, slow, fast, nodes), atol=1e-14)


def test_rejects_transfer_table_with_different_velocity_centres(tmp_path, monkeypatch):
    import json
    import pytest

    source = tmp_path / "retention.json"
    source.write_text(json.dumps({
        "retention_transfer_table": {"v_slow_center": 1.1, "v_fast_center": 1.67}
    }))
    monkeypatch.setattr(STEP, "RETENTION_SRC", source)
    with pytest.raises(ValueError, match="velocity-tier centres"):
        STEP.load_retention_transfer_table()
