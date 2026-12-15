"""
GNSS Lecture 7 — GPS Augmentation
Synthetic demonstration: standalone GNSS, local DGPS, wide-area correction,
and qualitative A-GPS/TTFF behavior.

Run: python gps_augmentation.py
Dependencies: numpy, matplotlib
"""
from __future__ import annotations
import numpy as np
import matplotlib.pyplot as plt

C = 299_792_458.0
RNG = np.random.default_rng(7)


def make_satellites(n=8, radius=20_200_000.0):
    """Synthetic satellite coordinates in a local Cartesian frame."""
    az = np.linspace(0, 2*np.pi, n, endpoint=False) + 0.13
    el = np.deg2rad(np.array([25, 38, 52, 65, 30, 45, 58, 72])[:n])
    # Unit line-of-sight vectors; synthetic geometry only.
    u = np.column_stack((np.cos(el)*np.cos(az),
                         np.cos(el)*np.sin(az), np.sin(el)))
    return radius*u


def ranges(receiver, satellites):
    return np.linalg.norm(satellites - receiver[None, :], axis=1)


def solve_position(satellites, pseudoranges, x0=None, max_iter=20):
    """Iterative least-squares solution for [x,y,z, receiver clock range]."""
    x = np.zeros(3) if x0 is None else np.array(x0, dtype=float).copy()
    cb = 0.0
    for _ in range(max_iter):
        rho = np.linalg.norm(satellites - x[None, :], axis=1)
        H = np.column_stack(((x[None, :] - satellites) / rho[:, None],
                             np.ones(len(rho))))
        residual = pseudoranges - (rho + cb)
        dx, *_ = np.linalg.lstsq(H, residual, rcond=None)
        x += dx[:3]
        cb += dx[3]
        if np.linalg.norm(dx) < 1e-5:
            break
    return x, cb


def inverse_distance_weights(stations, rover, power=2.0):
    d = np.linalg.norm(stations[:, :2] - rover[None, :2], axis=1)
    if np.any(d < 1e-9):
        w = np.zeros_like(d)
        w[np.argmin(d)] = 1.0
        return w
    q = 1.0 / d**power
    return q / q.sum()


def run_demo(show=True):
    # Truth positions in local Cartesian coordinates (m).
    ref = np.array([0.0, 0.0, 0.0])
    rover = np.array([1_500.0, 900.0, 30.0])
    satellites = make_satellites(8)

    # Common satellite-dependent range errors plus receiver-specific noise.
    common = np.array([7.0, -4.5, 5.5, -6.0, 3.0, 8.0, -2.5, 4.0])
    ref_noise = RNG.normal(0, 0.35, len(common))
    rover_noise = RNG.normal(0, 0.45, len(common))

    pr_ref = ranges(ref, satellites) + common + ref_noise
    pr_rover = ranges(rover, satellites) + common + rover_noise

    # Reference receiver knows its coordinates; correction = predicted - measured.
    corr_local = ranges(ref, satellites) - pr_ref
    pr_rover_local = pr_rover + corr_local

    x_standalone, _ = solve_position(satellites, pr_rover)
    x_local, _ = solve_position(satellites, pr_rover_local)

    # Wide-area conceptual model: four reference stations observe a spatially
    # varying component of the common error; interpolate station corrections.
    stations = np.array([[-5_000., -4_000., 0.],
                         [ 5_000., -4_000., 0.],
                         [-5_000.,  4_000., 0.],
                         [ 5_000.,  4_000., 0.]])
    # Smooth spatial decorrelation added to each station's satellite error.
    station_corr = []
    for st in stations:
        spatial = 0.00025*st[0] - 0.00018*st[1]
        station_corr.append(-(common + spatial) + RNG.normal(0, 0.25, len(common)))
    station_corr = np.asarray(station_corr)
    w = inverse_distance_weights(stations, rover, power=2)
    corr_wide = w @ station_corr
    x_wide, _ = solve_position(satellites, pr_rover + corr_wide)

    errors = {
        "Standalone": np.linalg.norm(x_standalone-rover),
        "Local DGPS": np.linalg.norm(x_local-rover),
        "Wide-area": np.linalg.norm(x_wide-rover),
    }
    print("Position solution (local Cartesian frame)")
    print(f"True rover position: {rover}")
    for label, pos in [("Standalone", x_standalone),
                       ("Local DGPS", x_local),
                       ("Wide-area", x_wide)]:
        print(f"{label:12s}: {pos.round(3)} m | 3-D error = {errors[label]:.3f} m")
    print("\nWide-area station weights:", np.round(w, 3))

    # Plot position error comparison.
    if show:
        fig, ax = plt.subplots(figsize=(8, 4.5))
        ax.bar(list(errors), list(errors.values()))
        ax.set_ylabel("3-D position error (m)")
        ax.set_title("Illustrative GPS augmentation: position error")
        ax.grid(True, axis="y", alpha=.3)
        plt.tight_layout()

        # TTFF illustrative curves: signal level increases to the right.
        signal_dbm = np.linspace(-160, -128, 160)
        # Baseline acquisition time falls with stronger signal.
        base = 5 + 105*np.exp(-(signal_dbm+160)/8.5)
        cases = [
            ("Almanac only", 1.00),
            ("Ephemeris + time", 0.72),
            ("+ approximate position", 0.48),
            ("+ predicted Doppler/code phase", 0.32),
        ]
        fig, ax = plt.subplots(figsize=(8, 4.8))
        for label, factor in cases:
            ax.plot(signal_dbm, factor*base, label=label)
        ax.set_xlabel("Illustrative signal strength (dBm)")
        ax.set_ylabel("Illustrative TTFF (s)")
        ax.set_title("A-GPS aiding information and time to first fix")
        ax.grid(True, alpha=.3)
        ax.legend()
        plt.tight_layout()

        # Architecture summary graphic.
        fig, ax = plt.subplots(figsize=(8, 2.8))
        ax.axis("off")
        table = ax.table(
            cellText=[["Correction delivery", "Satellite broadcast", "Ground radio link"],
                      ["Typical coverage", "Wide region", "Local service area"],
                      ["Aviation example", "WAAS", "Airport GBAS"],
                      ["Shared purpose", "Corrections + integrity", "Corrections + integrity"]],
            colLabels=["Feature", "SBAS", "GBAS"], loc="center", cellLoc="center")
        table.auto_set_font_size(False)
        table.set_fontsize(9)
        table.scale(1, 1.7)
        ax.set_title("SBAS vs GBAS — architecture-level comparison", pad=12)
        plt.tight_layout()
        plt.show()

    return errors


if __name__ == "__main__":
    run_demo(show=True)
