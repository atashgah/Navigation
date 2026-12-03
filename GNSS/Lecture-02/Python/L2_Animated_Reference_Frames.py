"""Animated demonstrations and graph tests for Lecture 2.

Run from this folder or any working directory:
    python L2_Animated_Reference_Frames.py

The script imports the convention-explicit functions from the parent
Lecture-02 folder and writes PNG/GIF outputs to ./outputs.
"""
from __future__ import annotations

from pathlib import Path
import sys
import numpy as np
import matplotlib

# Select a non-interactive backend for reliable batch generation.
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
OUTPUT_DIR = HERE / "outputs"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from reference_frames import (  # noqa: E402
    EARTH_ROTATION_RATE,
    R_x,
    R_y,
    R_z,
    C_ECEF_ECI,
    C_ECEF_ENU,
    C_ENU_BODY,
    C_D_A,
    small_angle_dcm,
    dcm_metrics,
    assert_rotation_matrix,
)


def _savefig(fig: plt.Figure, filename: str) -> Path:
    path = OUTPUT_DIR / filename
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def run_numerical_tests() -> dict[str, float]:
    """Check representative frame transformations and rotation properties."""
    theta = np.deg2rad(37.0)
    C_earth = C_ECEF_ECI(theta)
    assert_rotation_matrix(C_earth)

    lat, lon = np.deg2rad(42.0), np.deg2rad(17.0)
    C_ecef_enu = C_ECEF_ENU(lat, lon)
    assert_rotation_matrix(C_ecef_enu)
    v_enu = np.array([120.0, -35.0, 8.0])
    v_ecef = C_ecef_enu @ v_enu
    v_enu_back = C_ecef_enu.T @ v_ecef
    assert np.allclose(v_enu, v_enu_back, atol=1e-10)

    C_body = C_ENU_BODY(np.deg2rad(28), np.deg2rad(-7), np.deg2rad(13))
    assert_rotation_matrix(C_body)
    v_body = np.array([1.0, 0.3, -0.2])
    assert np.allclose(C_body.T @ (C_body @ v_body), v_body, atol=1e-12)

    alpha, beta, gamma = np.deg2rad([0.3, -0.2, 0.15])
    C_exact = C_D_A(alpha, beta, gamma)
    C_first_order = small_angle_dcm(alpha, beta, gamma)
    metrics = dcm_metrics(C_exact)
    assert metrics["orthogonality_error"] < 1e-10
    assert abs(metrics["determinant"] - 1.0) < 1e-10

    result = {
        "ecef_enu_round_trip_error": float(np.linalg.norm(v_enu - v_enu_back)),
        "body_round_trip_error": float(np.linalg.norm(C_body.T @ (C_body @ v_body) - v_body)),
        "exact_dcm_orthogonality_error": metrics["orthogonality_error"],
        "exact_dcm_determinant": metrics["determinant"],
        "small_angle_approximation_error": float(np.linalg.norm(C_exact - C_first_order, ord="fro")),
    }
    return result


def plot_rotation_matrix_elements() -> Path:
    """Plot the nine entries of an elementary z-axis DCM versus angle."""
    angle_deg = np.linspace(0.0, 360.0, 721)
    matrices = np.array([R_z(np.deg2rad(a)) for a in angle_deg])
    fig, ax = plt.subplots(figsize=(10.5, 5.6))
    labels = [r"$C_{11}$", r"$C_{12}$", r"$C_{21}$", r"$C_{22}$", r"$C_{33}$"]
    indices = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 2)]
    for label, (i, j) in zip(labels, indices):
        ax.plot(angle_deg, matrices[:, i, j], label=label, linewidth=2)
    ax.set(title="Elements of the elementary z-axis rotation matrix",
           xlabel="Rotation angle (degrees)", ylabel="Matrix element value")
    ax.set_xlim(0, 360)
    ax.set_ylim(-1.1, 1.1)
    ax.set_xticks(np.arange(0, 361, 45))
    ax.grid(True, alpha=0.3)
    ax.legend(ncol=5, loc="upper center")
    fig.tight_layout()
    return _savefig(fig, "01_rotation_matrix_elements.png")


def plot_small_angle_error() -> Path:
    """Compare exact and first-order small-angle matrices as angle grows."""
    max_angle_deg = np.linspace(0.0, 20.0, 201)
    exact_error, approx_orth_error = [], []
    for eps_deg in max_angle_deg:
        eps = np.deg2rad(eps_deg)
        alpha, beta, gamma = eps, -0.7 * eps, 0.5 * eps
        exact = C_D_A(alpha, beta, gamma)
        approx = small_angle_dcm(alpha, beta, gamma)
        exact_error.append(np.linalg.norm(exact - approx, ord="fro"))
        approx_orth_error.append(np.linalg.norm(approx @ approx.T - np.eye(3), ord="fro"))

    fig, ax = plt.subplots(figsize=(9.5, 5.4))
    ax.plot(max_angle_deg, exact_error, linewidth=2.4,
            label="||C exact − C first-order||F")
    ax.plot(max_angle_deg, approx_orth_error, linewidth=2.4,
            label="Approximation orthogonality defect")
    ax.set(title="Accuracy limits of the first-order small-angle approximation",
           xlabel="Maximum angle magnitude (degrees)", ylabel="Frobenius norm")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    return _savefig(fig, "02_small_angle_error.png")


def plot_dcm_quality() -> Path:
    """Plot determinant and orthogonality checks over a body-attitude sweep."""
    yaw_deg = np.linspace(-180.0, 180.0, 361)
    orth_error, determinant = [], []
    for yaw in yaw_deg:
        C = C_ENU_BODY(np.deg2rad(yaw), np.deg2rad(12.0), np.deg2rad(-8.0))
        metric = dcm_metrics(C)
        orth_error.append(metric["orthogonality_error"])
        determinant.append(metric["determinant"])

    fig, ax1 = plt.subplots(figsize=(9.5, 5.4))
    line1 = ax1.plot(yaw_deg, orth_error, linewidth=2.2,
                     label="Orthogonality error ||CCᵀ − I||F")
    ax1.set_xlabel("Yaw angle (degrees)")
    ax1.set_ylabel("Orthogonality error (Frobenius norm)")
    ax1.grid(True, alpha=0.3)
    ax2 = ax1.twinx()
    line2 = ax2.plot(yaw_deg, determinant, linewidth=2.2, linestyle="--",
                     label="det(C)")
    ax2.set_ylabel("Determinant")
    ax2.set_ylim(0.95, 1.05)
    lines = line1 + line2
    ax1.legend(lines, [line.get_label() for line in lines], loc="best")
    ax1.set_title("DCM quality checks for the lecture body-to-ENU sequence")
    fig.tight_layout()
    return _savefig(fig, "03_dcm_quality.png")


def plot_ecef_enu_frames() -> Path:
    """Draw Earth-centred ECEF axes and a local ENU triad at a test location."""
    lat, lon = np.deg2rad(42.0), np.deg2rad(17.0)
    C_ecef_enu = C_ECEF_ENU(lat, lon)
    origin = C_ecef_enu[:, 2]  # unit ellipsoid-normal Up direction
    scale = 1.0
    fig = plt.figure(figsize=(9.2, 7.2))
    ax = fig.add_subplot(111, projection="3d")

    u = np.linspace(0, 2 * np.pi, 60)
    v = np.linspace(0, np.pi, 30)
    x = np.outer(np.cos(u), np.sin(v))
    y = np.outer(np.sin(u), np.sin(v))
    z = np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(x, y, z, alpha=0.12, linewidth=0)

    basis_ecef = np.eye(3)
    ecef_colors = ["tab:red", "tab:green", "tab:blue"]
    local_colors = ["tab:orange", "tab:purple", "tab:brown"]
    for i, label in enumerate(["ECEF X", "ECEF Y", "ECEF Z"]):
        vec = basis_ecef[:, i]
        ax.quiver(0, 0, 0, *vec, length=1.35, normalize=True, linewidth=2,
                  color=ecef_colors[i], label=label)
    ax.scatter(*origin, s=35, marker="o", color="black", label="Local origin direction")
    for i, label in enumerate(["East", "North", "Up"]):
        vec = C_ecef_enu[:, i]
        ax.quiver(*origin, *vec, length=0.55, normalize=True, linewidth=2.5,
                  color=local_colors[i], label=f"Local {label}")
    ax.set(title="ECEF and local ENU reference frames\n"
                "Illustrative geodetic location: latitude 42°, longitude 17°",
           xlabel="ECEF X", ylabel="ECEF Y", zlabel="ECEF Z")
    ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.5, 1.5); ax.set_zlim(-1.5, 1.5)
    ax.set_box_aspect((1, 1, 1))
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
    fig.tight_layout()
    return _savefig(fig, "04_ecef_enu_frames.png")


def plot_vector_trajectory() -> Path:
    """Plot an inertially fixed vector's components in the rotating ECEF frame."""
    theta = np.linspace(0.0, 2.0 * np.pi, 500)
    r_eci = np.array([1.0, 0.35, 0.2])
    r_ecef = np.array([C_ECEF_ECI(t) @ r_eci for t in theta])
    time_hours = theta / (2.0 * np.pi) * 23.9345  # illustrative sidereal-day mapping

    fig, ax = plt.subplots(figsize=(10, 5.6))
    for i, comp in enumerate(["x", "y", "z"]):
        ax.plot(time_hours, r_ecef[:, i], linewidth=2, label=f"ECEF {comp}")
    ax.set(title="Components of an inertially fixed vector in the rotating ECEF frame",
           xlabel="Elapsed time (hours; one idealized Earth rotation)",
           ylabel="Vector component (normalized units)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    return _savefig(fig, "05_eci_fixed_vector_in_ecef.png")


def build_eci_ecef_animation(frames: int = 48) -> FuncAnimation:
    """Animate ECEF axes rotating relative to fixed ECI axes."""
    fig = plt.figure(figsize=(7.4, 6.4))
    ax = fig.add_subplot(111, projection="3d")
    u = np.linspace(0, 2 * np.pi, 48)
    v = np.linspace(0, np.pi, 24)
    xs = np.outer(np.cos(u), np.sin(v))
    ys = np.outer(np.sin(u), np.sin(v))
    zs = np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xs, ys, zs, alpha=0.10, linewidth=0)

    colors = ["tab:red", "tab:green", "tab:blue"]
    labels = ["X", "Y", "Z"]
    eci_lines = []
    ecef_lines = []
    for i, (color, label) in enumerate(zip(colors, labels)):
        eci_lines.append(ax.plot([0, np.eye(3)[0, i]],
                                 [0, np.eye(3)[1, i]],
                                 [0, np.eye(3)[2, i]], color=color,
                                 linewidth=2.2, label=f"ECI {label}")[0])
        ecef_lines.append(ax.plot([0, 0], [0, 0], [0, 0], color=color,
                                  linewidth=3.0, linestyle="--",
                                  label=f"ECEF {label}")[0])

    inertial_vector = np.array([1.0, 0.35, 0.2])
    point, = ax.plot([inertial_vector[0]], [inertial_vector[1]],
                     [inertial_vector[2]], marker="o", markersize=7,
                     linestyle="", label="Fixed ECI vector tip")
    coordinate_text = ax.text2D(0.02, 0.96, "", transform=ax.transAxes,
                                fontsize=9, va="top",
                                bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
    title = ax.set_title("")
    ax.set(xlabel="X", ylabel="Y", zlabel="Z",
           xlim=(-1.5, 1.5), ylim=(-1.5, 1.5), zlim=(-1.5, 1.5))
    ax.set_box_aspect((1, 1, 1))
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)

    def update(frame: int):
        theta = 2.0 * np.pi * frame / (frames - 1)
        C = C_ECEF_ECI(theta)
        for i in range(3):
            vec = C.T[:, i]  # ECEF basis vectors expressed in ECI coordinates
            ecef_lines[i].set_data_3d([0, vec[0]], [0, vec[1]], [0, vec[2]])
        r_ecef = C @ inertial_vector
        coordinate_text.set_text(
            "Fixed vector components in ECEF\n"
            f"[{r_ecef[0]: .2f}, {r_ecef[1]: .2f}, {r_ecef[2]: .2f}]"
        )
        title.set_text(f"ECI is fixed; ECEF rotates about z  |  Earth angle = {np.rad2deg(theta):.0f}°")
        return [*eci_lines, *ecef_lines, point, coordinate_text, title]

    return FuncAnimation(fig, update, frames=frames, interval=1000 / 12,
                         blit=False, repeat=True)


def build_body_attitude_animation(frames: int = 48) -> FuncAnimation:
    """Animate body axes relative to ENU using the lecture-specific Euler order."""
    fig = plt.figure(figsize=(7.4, 6.4))
    ax = fig.add_subplot(111, projection="3d")
    colors = ["tab:red", "tab:green", "tab:blue"]
    names = ["Body x", "Body y", "Body z"]
    local_names = ["East", "North", "Up"]
    for i, (color, name) in enumerate(zip(colors, local_names)):
        v = np.eye(3)[:, i]
        ax.plot([0, v[0]], [0, v[1]], [0, v[2]], color=color,
                linewidth=1.6, linestyle=":", label=f"ENU {name}")
    body_lines = [ax.plot([0, 0], [0, 0], [0, 0], color=colors[i],
                          linewidth=3, label=names[i])[0] for i in range(3)]
    title = ax.set_title("")
    ax.set(xlabel="East", ylabel="North", zlabel="Up",
           xlim=(-1.2, 1.2), ylim=(-1.2, 1.2), zlim=(-1.2, 1.2))
    ax.set_box_aspect((1, 1, 1))
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)

    def update(frame: int):
        phase = 2.0 * np.pi * frame / (frames - 1)
        yaw = np.deg2rad(65.0) * frame / (frames - 1)
        pitch = np.deg2rad(18.0) * np.sin(phase)
        roll = np.deg2rad(25.0) * np.cos(phase)
        C = C_ENU_BODY(yaw, pitch, roll)
        for i in range(3):
            v = C[:, i]
            body_lines[i].set_data_3d([0, v[0]], [0, v[1]], [0, v[2]])
        title.set_text("Body axes in ENU  |  "
                       f"yaw={np.rad2deg(yaw):.0f}°, "
                       f"pitch={np.rad2deg(pitch):.0f}°, "
                       f"roll={np.rad2deg(roll):.0f}°")
        return [*body_lines, title]

    return FuncAnimation(fig, update, frames=frames, interval=1000 / 12,
                         blit=False, repeat=True)


def save_animations() -> list[Path]:
    """Save the two animations as GIF files; requires Pillow."""
    files = []
    for animation_builder, filename in [
        (build_eci_ecef_animation, "eci_ecef_rotation.gif"),
        (build_body_attitude_animation, "body_attitude_in_enu.gif"),
    ]:
        animation = animation_builder(frames=48)
        path = OUTPUT_DIR / filename
        animation.save(path, writer=PillowWriter(fps=12), dpi=90)
        plt.close(animation._fig)
        files.append(path)
    return files


def run_all(save_gifs: bool = True) -> dict[str, list[str] | dict[str, float]]:
    """Run numerical checks, generate static graphs and optionally GIFs."""
    metrics = run_numerical_tests()
    graph_files = [
        plot_rotation_matrix_elements(),
        plot_small_angle_error(),
        plot_dcm_quality(),
        plot_ecef_enu_frames(),
        plot_vector_trajectory(),
    ]
    gif_files = save_animations() if save_gifs else []
    return {
        "tests": metrics,
        "graphs": [str(p) for p in graph_files],
        "animations": [str(p) for p in gif_files],
    }


if __name__ == "__main__":
    results = run_all(save_gifs=True)
    print("Numerical test results:")
    for key, value in results["tests"].items():
        print(f"  {key}: {value:.6e}")
    print("\nGenerated graph files:")
    for item in results["graphs"]:
        print(f"  {item}")
    print("\nGenerated animation files:")
    for item in results["animations"]:
        print(f"  {item}")
    print("\nAll animated-reference-frame tests completed successfully.")
