"""Pytest checks for Lecture 2 animation and graph examples."""
import numpy as np
from pathlib import Path
import sys

TEST_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = TEST_DIR.parent
sys.path.insert(0, str(PROJECT_ROOT))
sys.path.insert(0, str(TEST_DIR))

from reference_frames import (  # noqa: E402
    C_ECEF_ECI, C_ECEF_ENU, C_ENU_BODY, C_D_A,
    small_angle_dcm, dcm_metrics,
)


def test_eci_to_ecef_is_orthogonal():
    C = C_ECEF_ECI(np.deg2rad(123.4))
    m = dcm_metrics(C)
    assert m["orthogonality_error"] < 1e-12
    assert abs(m["determinant"] - 1.0) < 1e-12


def test_ecef_enu_round_trip():
    C = C_ECEF_ENU(np.deg2rad(42), np.deg2rad(17))
    v_enu = np.array([10.0, -20.0, 3.5])
    assert np.allclose(C.T @ (C @ v_enu), v_enu, atol=1e-12)


def test_body_enu_round_trip_lecture_sequence():
    C = C_ENU_BODY(np.deg2rad(28), np.deg2rad(-7), np.deg2rad(13))
    v = np.array([0.6, -0.2, 1.0])
    assert np.allclose(C.T @ (C @ v), v, atol=1e-12)


def test_small_angle_error_decreases_for_smaller_angles():
    def error(degrees):
        a, b, g = np.deg2rad([degrees, -0.7 * degrees, 0.5 * degrees])
        return np.linalg.norm(C_D_A(a, b, g) - small_angle_dcm(a, b, g), ord="fro")
    assert error(0.1) < error(1.0) < error(5.0)
