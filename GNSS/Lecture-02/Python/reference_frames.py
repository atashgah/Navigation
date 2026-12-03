"""Reference-frame and coordinate-transformation examples for Lecture 2.

Convention used throughout
--------------------------
C_DEST_SRC maps vector components from SRC to DEST:
    r_DEST = C_DEST_SRC @ r_SRC

Angles are in radians. All frames are right-handed. The functions below
make their frame conventions explicit; other textbooks may use different
signs or Euler-angle sequences.

Dependencies: NumPy
"""

from __future__ import annotations

import numpy as np

EARTH_ROTATION_RATE = 7.2921150e-5  # rad/s, simplified constant-rate model


def deg2rad(angle_deg: float) -> float:
    """Convert degrees to radians."""
    return float(np.deg2rad(angle_deg))


def _as_vector3(vector: np.ndarray) -> np.ndarray:
    """Return a validated 3-element column vector."""
    arr = np.asarray(vector, dtype=float).reshape(-1)
    if arr.size != 3:
        raise ValueError("A 3-D vector must contain exactly three elements.")
    return arr


def apply_dcm(C_dest_src: np.ndarray, vector_src: np.ndarray) -> np.ndarray:
    """Transform a 3-D vector using C_DEST_SRC."""
    C = np.asarray(C_dest_src, dtype=float)
    if C.shape != (3, 3):
        raise ValueError("The DCM must have shape (3, 3).")
    return C @ _as_vector3(vector_src)


def R_x(angle: float) -> np.ndarray:
    """Right-handed elementary rotation about x (radians)."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[1.0, 0.0, 0.0],
                     [0.0, c, -s],
                     [0.0, s, c]])


def R_y(angle: float) -> np.ndarray:
    """Right-handed elementary rotation about y (radians)."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, 0.0, s],
                     [0.0, 1.0, 0.0],
                     [-s, 0.0, c]])


def R_z(angle: float) -> np.ndarray:
    """Right-handed elementary rotation about z (radians)."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0.0],
                     [s, c, 0.0],
                     [0.0, 0.0, 1.0]])


def C_ECEF_ECI(earth_rotation_angle: float) -> np.ndarray:
    """Map ECI components to ECEF components for Earth angle theta.

    This is a simplified rotation about the common z-axis:
        C_ECEF_ECI = R_z(-theta)
    """
    return R_z(-earth_rotation_angle)


def earth_rotation_angle(elapsed_seconds: float, initial_angle: float = 0.0) -> float:
    """Simplified Earth rotation angle: theta = theta0 + omega_E * dt."""
    return float(initial_angle + EARTH_ROTATION_RATE * elapsed_seconds)


def C_ECEF_ENU(latitude: float, longitude: float) -> np.ndarray:
    """Map ENU components to ECEF using geodetic latitude/longitude.

    ENU axes are East, North, Up. Up is the reference-ellipsoid normal.
    Inputs are radians. The returned matrix columns are the ENU unit axes
    expressed in ECEF coordinates.
    """
    phi, lam = float(latitude), float(longitude)
    sp, cp = np.sin(phi), np.cos(phi)
    sl, cl = np.sin(lam), np.cos(lam)
    return np.array([
        [-sl, -sp * cl, cp * cl],
        [ cl, -sp * sl, cp * sl],
        [0.0,       cp,      sp],
    ])


def C_ENU_ECEF(latitude: float, longitude: float) -> np.ndarray:
    """Map ECEF components to ENU components."""
    return C_ECEF_ENU(latitude, longitude).T


def C_ENU_NED() -> np.ndarray:
    """Map NED components [North, East, Down] to ENU [East, North, Up]."""
    return np.array([[0.0, 1.0, 0.0],
                     [1.0, 0.0, 0.0],
                     [0.0, 0.0, -1.0]])


def C_NED_ENU() -> np.ndarray:
    """Map ENU components to NED components."""
    return C_ENU_NED().T


def C_WANDER_ENU(wander_angle: float) -> np.ndarray:
    """Map ENU components to a wander frame.

    The wander-frame x-axis is rotated counter-clockwise from East toward
    North by +alpha. Both frames share the same Up axis. Therefore the
    component transformation is R_z(-alpha).
    """
    return R_z(-wander_angle)


def C_ENU_WANDER(wander_angle: float) -> np.ndarray:
    """Map wander-frame components to ENU components."""
    return C_WANDER_ENU(wander_angle).T


def C_ECEF_WANDER(latitude: float, longitude: float,
                  wander_angle: float) -> np.ndarray:
    """Map wander-frame components to ECEF via wander -> ENU -> ECEF."""
    return C_ECEF_ENU(latitude, longitude) @ C_ENU_WANDER(wander_angle)


def C_WANDER_ECEF(latitude: float, longitude: float,
                  wander_angle: float) -> np.ndarray:
    """Map ECEF components to wander-frame components."""
    return C_ECEF_WANDER(latitude, longitude, wander_angle).T


def C_ENU_BODY(yaw: float, pitch: float, roll: float) -> np.ndarray:
    """Map body components to the local-level ENU frame.

    This follows the explicit lecture matrix R_b^l (slide 19):
        C_ENU_BODY = Rz(yaw) @ Rx(pitch) @ Ry(roll)
    and expands to the matrix printed in the presentation. The rightmost
    matrix acts first on a column vector. Angles and signs are those of
    the lecture's equation; do not replace this with a generic yaw-pitch-
    roll sequence from another convention.
    """
    return R_z(yaw) @ R_x(pitch) @ R_y(roll)


def C_BODY_ENU(yaw: float, pitch: float, roll: float) -> np.ndarray:
    """Map ENU components to body components (inverse DCM)."""
    return C_ENU_BODY(yaw, pitch, roll).T


def C_ECEF_BODY(latitude: float, longitude: float,
                yaw: float, pitch: float, roll: float) -> np.ndarray:
    """Map body components to ECEF via body -> ENU -> ECEF."""
    return C_ECEF_ENU(latitude, longitude) @ C_ENU_BODY(yaw, pitch, roll)


def C_ECI_BODY(latitude: float, longitude: float,
               yaw: float, pitch: float, roll: float,
               earth_rotation: float) -> np.ndarray:
    """Map body components to ECI via body -> ENU -> ECEF -> ECI."""
    C_eci_ecef = C_ECEF_ECI(earth_rotation).T
    return C_eci_ecef @ C_ECEF_BODY(latitude, longitude, yaw, pitch, roll)


def C_D_A(alpha: float, beta: float, gamma: float) -> np.ndarray:
    """Exact three-angle transformation shown on lecture slide 14.

    The matrix is R_y(-alpha) @ R_x(-beta) @ R_z(-gamma), with the
    rightmost elementary rotation acting first.
    """
    return R_y(-alpha) @ R_x(-beta) @ R_z(-gamma)


def small_angle_dcm(alpha: float, beta: float, gamma: float) -> np.ndarray:
    """First-order small-angle approximation from lecture slide 14.

    For the slide's (alpha, beta, gamma) convention:
        C_D_A ~= [[1, gamma, -alpha],
                  [-gamma, 1, beta],
                  [alpha, -beta, 1]]
    This approximation is not exactly orthogonal.
    """
    return np.array([[1.0, gamma, -alpha],
                     [-gamma, 1.0, beta],
                     [alpha, -beta, 1.0]])


def extract_yaw_pitch_roll(C_enu_body: np.ndarray) -> tuple[float, float, float]:
    """Extract lecture-convention (yaw, pitch, roll) from C_ENU_BODY.

    Uses the slide 19 equations with atan2 for quadrant awareness. Raises
    ValueError at the pitch singularity, where yaw and roll are coupled.
    """
    C = np.asarray(C_enu_body, dtype=float)
    if C.shape != (3, 3):
        raise ValueError("The DCM must have shape (3, 3).")
    denom = float(np.hypot(C[0, 1], C[1, 1]))
    if denom < 1e-10:
        raise ValueError("Yaw/roll extraction is singular near pitch = +/-90 degrees.")
    pitch = float(np.arctan2(C[2, 1], denom))
    yaw = float(-np.arctan2(C[0, 1], C[1, 1]))
    roll = float(-np.arctan2(C[2, 0], C[2, 2]))
    return yaw, pitch, roll


def dcm_metrics(C: np.ndarray) -> dict[str, float]:
    """Return orthogonality error and determinant for a candidate DCM."""
    matrix = np.asarray(C, dtype=float)
    if matrix.shape != (3, 3):
        raise ValueError("The DCM must have shape (3, 3).")
    return {
        "orthogonality_error": float(np.linalg.norm(matrix @ matrix.T - np.eye(3), ord="fro")),
        "determinant": float(np.linalg.det(matrix)),
    }


def assert_rotation_matrix(C: np.ndarray, atol: float = 1e-10) -> None:
    """Raise AssertionError unless C is a proper orthogonal matrix."""
    metrics = dcm_metrics(C)
    if metrics["orthogonality_error"] > atol:
        raise AssertionError(f"DCM is not orthogonal: {metrics}")
    if not np.isclose(metrics["determinant"], 1.0, atol=atol):
        raise AssertionError(f"DCM determinant is not +1: {metrics}")


if __name__ == "__main__":
    # Compact command-line demo. Run: python reference_frames.py
    theta = deg2rad(30.0)
    C_ecef_eci = C_ECEF_ECI(theta)
    r_eci = np.array([1.0, 0.0, 0.0])
    r_ecef = apply_dcm(C_ecef_eci, r_eci)

    lat, lon = deg2rad(45.0), deg2rad(30.0)
    C_ecef_enu = C_ECEF_ENU(lat, lon)
    r_enu = np.array([100.0, 20.0, 5.0])
    r_ecef_local = apply_dcm(C_ecef_enu, r_enu)
    r_enu_recovered = apply_dcm(C_ecef_enu.T, r_ecef_local)

    C_enu_body = C_ENU_BODY(deg2rad(20), deg2rad(5), deg2rad(-10))
    assert_rotation_matrix(C_ecef_eci)
    assert_rotation_matrix(C_ecef_enu)
    assert_rotation_matrix(C_enu_body)
    assert np.allclose(r_enu, r_enu_recovered)

    print("ECI -> ECEF example (theta = 30 deg):", np.round(r_ecef, 6))
    print("ENU -> ECEF -> ENU round-trip:", np.round(r_enu_recovered, 6))
    print("Body-to-ENU DCM metrics:", dcm_metrics(C_enu_body))
    print("All checks passed.")
