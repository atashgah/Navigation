"""GNSS Lecture 6: GPS/GNSS error-source simulation.

Self-contained educational simulation based on the topics in L6-GNSS.pdf:
clock/orbit errors, ionospheric delay, tropospheric delay, multipath/receiver
noise, UERE, and the influence of satellite geometry on position accuracy.

Requirements: Python 3.9+, NumPy, Matplotlib. No external data or toolboxes.
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# GNSS constants and illustrative error-budget values
# ---------------------------------------------------------------------------
C_LIGHT = 299_792_458.0       # speed of light [m/s]
GPS_L1_HZ = 1_575.42e6        # GPS L1 carrier frequency [Hz]
GPS_L2_HZ = 1_227.60e6        # GPS L2 carrier frequency [Hz]
EARTH_RADIUS_KM = 6_371.0
IONOSPHERE_HEIGHT_KM = 350.0

# Illustrative 1-sigma residual errors AFTER applying nominal corrections.
# These are teaching values, not a receiver performance specification.
UERE_SIGMAS_M = {
    "Ephemeris residual": 0.70,
    "Satellite-clock residual": 0.50,
    "Ionosphere residual": 0.80,
    "Troposphere residual": 0.20,
    "Multipath residual": 0.40,
    "Receiver measurement noise": 0.30,
}


def ionospheric_delay_m(tec_tecu, frequency_hz):
    """First-order code-range ionospheric delay [m].

    TEC is supplied in TECU (1 TECU = 1e16 electrons/m^2). The first-order
    delay is 40.3 * TEC / f^2. Carrier-phase ionospheric contribution has the
    opposite sign to the code-range contribution.
    """
    tec_electrons_m2 = np.asarray(tec_tecu, dtype=float) * 1.0e16
    return 40.3 * tec_electrons_m2 / np.asarray(frequency_hz, dtype=float) ** 2


def thin_shell_mapping(elevation_deg, shell_height_km=IONOSPHERE_HEIGHT_KM):
    """Obliquity factor for a thin-shell ionosphere model."""
    elevation = np.deg2rad(np.asarray(elevation_deg, dtype=float))
    ratio = EARTH_RADIUS_KM * np.cos(elevation) / (
        EARTH_RADIUS_KM + shell_height_km
    )
    return 1.0 / np.sqrt(1.0 - ratio**2)


def tropospheric_delay_m(elevation_deg, zhd_m=2.30, zwd_m=0.15):
    """Simple slant tropospheric delay [m].

    Uses a secant elevation mapping, m(e)=1/sin(e), as a transparent
    classroom approximation. It is not a full Saastamoinen/Niell model.
    """
    elevation = np.asarray(elevation_deg, dtype=float)
    safe_elevation = np.maximum(elevation, 5.0)
    mapping = 1.0 / np.sin(np.deg2rad(safe_elevation))
    return (zhd_m + zwd_m) * mapping


def ionosphere_free_code(P1_m, P2_m, f1_hz=GPS_L1_HZ, f2_hz=GPS_L2_HZ):
    """Dual-frequency first-order ionosphere-free code combination [m]."""
    f1_sq = f1_hz**2
    f2_sq = f2_hz**2
    return (f1_sq * np.asarray(P1_m) - f2_sq * np.asarray(P2_m)) / (f1_sq - f2_sq)


def local_geometry(azimuth_deg, elevation_deg):
    """Return the linearized pseudorange design matrix in local ENU axes.

    Azimuth is clockwise from north. The unknown vector is [dE,dN,dU,cb],
    where cb is receiver clock bias expressed in metres.
    """
    az = np.deg2rad(np.asarray(azimuth_deg, dtype=float))
    el = np.deg2rad(np.asarray(elevation_deg, dtype=float))
    u_east = np.cos(el) * np.sin(az)ً
    u_north = np.cos(el) * np.cos(az)
    u_up = np.sin(el)
    return np.column_stack((-u_east, -u_north, -u_up, np.ones_like(u_east)))


def dop_values(H):
    """Compute GDOP/PDOP/HDOP/VDOP/TDOP from a geometry matrix."""
    q = np.linalg.pinv(H.T @ H)
    return {
        "GDOP": float(np.sqrt(np.trace(q))),
        "PDOP": float(np.sqrt(np.trace(q[:3, :3]))),
        "HDOP": float(np.sqrt(q[0, 0] + q[1, 1])),
        "VDOP": float(np.sqrt(q[2, 2])),
        "TDOP": float(np.sqrt(q[3, 3])),
    }


def monte_carlo_position_errors(H, sigma_range_m, n_mc, rng):
    """Linearized least-squares position-error Monte Carlo [m]."""
    n_sat = H.shape[0]
    range_errors = rng.normal(0.0, sigma_range_m, size=(n_sat, n_mc))
    state_errors = np.linalg.lstsq(H, range_errors, rcond=None)[0].T
    return state_errors[:, :3]


def run_simulation(seed=42, n_mc=3000, save_figures=True, show=True):
    """Run all examples, create figures, print key numerical results.

    Returns a dictionary containing the main results for further exploration
    in a Jupyter notebook.
    """
    rng = np.random.default_rng(seed)
    repo_root = Path(__file__).resolve().parents[1]
    output_dir = repo_root / "outputs"
    if save_figures:
        output_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 1. Elevation dependence of ionospheric and tropospheric delays
    # ------------------------------------------------------------------
    elevations = np.linspace(5.0, 90.0, 200)
    vertical_tec_tecu = 10.0
    iono_vertical_l1 = ionospheric_delay_m(vertical_tec_tecu, GPS_L1_HZ)
    iono_slant_l1 = iono_vertical_l1 * thin_shell_mapping(elevations)
    tropo_slant = tropospheric_delay_m(elevations)

    fig1, ax1 = plt.subplots(figsize=(9, 5.2))
    ax1.plot(elevations, iono_slant_l1, linewidth=2.2,
             label="First-order L1 ionospheric code delay")
    ax1.plot(elevations, tropo_slant, linewidth=2.2,
             label="Tropospheric delay (secant approximation)")
    ax1.set_xlabel("Satellite elevation angle (deg)")
    ax1.set_ylabel("Slant range delay (m)")
    ax1.set_title("Elevation dependence of atmospheric range delays")
    ax1.grid(True, alpha=0.35)
    ax1.legend()
    fig1.tight_layout()
    if save_figures:
        fig1.savefig(output_dir / "01_atmospheric_delays_vs_elevation.png", dpi=180)

    # ------------------------------------------------------------------
    # 2. Frequency dependence, code/phase sign, and dual-frequency removal
    # ------------------------------------------------------------------
    frequencies = np.linspace(0.8e9, 2.0e9, 300)
    delay_vs_frequency = ionospheric_delay_m(vertical_tec_tecu, frequencies)
    iono_l1 = float(ionospheric_delay_m(vertical_tec_tecu, GPS_L1_HZ))
    iono_l2 = float(ionospheric_delay_m(vertical_tec_tecu, GPS_L2_HZ))

    geometric_range = 20_200_000.0
    noise_l1 = float(rng.normal(0.0, 0.25))
    noise_l2 = float(rng.normal(0.0, 0.25))
    code_l1 = geometric_range + iono_l1 + noise_l1
    code_l2 = geometric_range + iono_l2 + noise_l2
    code_if = float(ionosphere_free_code(code_l1, code_l2))

    fig2, (ax2a, ax2b) = plt.subplots(1, 2, figsize=(12, 4.8))
    ax2a.plot(frequencies / 1e9, delay_vs_frequency, linewidth=2.2)
    ax2a.axvline(GPS_L1_HZ / 1e9, linestyle="--", linewidth=1.2,
                 label=f"GPS L1 ({GPS_L1_HZ / 1e9:.3f} GHz)")
    ax2a.axvline(GPS_L2_HZ / 1e9, linestyle="--", linewidth=1.2,
                 label=f"GPS L2 ({GPS_L2_HZ / 1e9:.3f} GHz)")
    ax2a.set_xlabel("Signal frequency (GHz)")
    ax2a.set_ylabel("First-order code delay (m)")
    ax2a.set_title("Ionospheric delay varies as 1/f²")
    ax2a.grid(True, alpha=0.35)
    ax2a.legend()

    ax2b.bar(["Code range", "Carrier-phase\ncontribution"], [iono_l1, -iono_l1])
    ax2b.axhline(0.0, color="black", linewidth=0.8)
    ax2b.set_ylabel("First-order ionospheric term (m)")
    ax2b.set_title("Opposite signs for code and carrier phase")
    ax2b.grid(True, axis="y", alpha=0.35)
    fig2.tight_layout()
    if save_figures:
        fig2.savefig(output_dir / "02_ionosphere_frequency_and_sign.png", dpi=180)

    # ------------------------------------------------------------------
    # 3. Local multipath: distinct receiver environments produce distinct
    #    range-error histories (illustrative synthetic signals).
    # ------------------------------------------------------------------
    time_s = np.linspace(0.0, 300.0, 600)
    multipath_rx_a = (0.32 * np.sin(2.0 * np.pi * time_s / 74.0)
                      + 0.12 * np.sin(2.0 * np.pi * time_s / 29.0)
                      + rng.normal(0.0, 0.04, time_s.size))
    multipath_rx_b = (0.28 * np.sin(2.0 * np.pi * time_s / 51.0 + 1.1)
                      + 0.10 * np.sin(2.0 * np.pi * time_s / 37.0 + 0.5)
                      + rng.normal(0.0, 0.04, time_s.size))

    fig_mp, ax_mp = plt.subplots(figsize=(9, 4.8))
    ax_mp.plot(time_s, multipath_rx_a, label="Receiver A: local multipath")
    ax_mp.plot(time_s, multipath_rx_b, label="Receiver B: local multipath")
    ax_mp.axhline(0.0, color="black", linewidth=0.8)
    ax_mp.set_xlabel("Time (s)")
    ax_mp.set_ylabel("Synthetic multipath range error (m)")
    ax_mp.set_title("Multipath is receiver-environment dependent")
    ax_mp.grid(True, alpha=0.35)
    ax_mp.legend()
    fig_mp.tight_layout()
    if save_figures:
        fig_mp.savefig(output_dir / "03_local_multipath_example.png", dpi=180)

    # Orbit error changes the predicted range through its line-of-sight
    # projection. The sign follows the chosen LOS/range-residual convention.
    az_example_deg, el_example_deg = 35.0, 40.0
    az_example = np.deg2rad(az_example_deg)
    el_example = np.deg2rad(el_example_deg)
    los_enu = np.array([np.cos(el_example) * np.sin(az_example),
                        np.cos(el_example) * np.cos(az_example),
                        np.sin(el_example)])
    satellite_position_error_enu_m = np.array([0.8, -0.5, 0.3])
    orbit_range_error_m = float(-np.dot(los_enu, satellite_position_error_enu_m))
    satellite_clock_offset_s = 2.0e-9
    satellite_clock_range_magnitude = C_LIGHT * abs(satellite_clock_offset_s)

    # ------------------------------------------------------------------
    # 4. UERE: root-sum-square of independent residual components
    # ------------------------------------------------------------------
    labels = list(UERE_SIGMAS_M.keys())
    sigma_values = np.array(list(UERE_SIGMAS_M.values()), dtype=float)
    sigma_uere = float(np.sqrt(np.sum(sigma_values**2)))

    fig3, ax3 = plt.subplots(figsize=(9, 5.2))
    bars = ax3.bar(labels, sigma_values)
    ax3.set_ylabel("Illustrative 1-sigma residual (m)")
    ax3.set_title(f"UERE error budget (RSS = {sigma_uere:.2f} m)")
    ax3.tick_params(axis="x", labelrotation=25)
    ax3.grid(True, axis="y", alpha=0.35)
    ax3.bar_label(bars, fmt="%.2f", padding=3)
    fig3.tight_layout()
    if save_figures:
        fig3.savefig(output_dir / "04_uere_error_budget.png", dpi=180)

    # ------------------------------------------------------------------
    # 4. Same UERE, different satellite geometry -> different position error
    # ------------------------------------------------------------------
    az_open = np.arange(0.0, 360.0, 45.0)
    el_open = np.array([25, 35, 50, 40, 65, 55, 30, 45], dtype=float)
    az_poor = np.array([0, 15, 30, 45, 60, 75, 90, 105], dtype=float)
    el_poor = np.array([15, 20, 25, 18, 28, 22, 17, 26], dtype=float)

    H_open = local_geometry(az_open, el_open)
    H_poor = local_geometry(az_poor, el_poor)
    dop_open = dop_values(H_open)
    dop_poor = dop_values(H_poor)

    errors_open = monte_carlo_position_errors(H_open, sigma_uere, n_mc, rng)
    errors_poor = monte_carlo_position_errors(H_poor, sigma_uere, n_mc, rng)
    norm_open = np.linalg.norm(errors_open, axis=1)
    norm_poor = np.linalg.norm(errors_poor, axis=1)
    rmse_open = float(np.sqrt(np.mean(norm_open**2)))
    rmse_poor = float(np.sqrt(np.mean(norm_poor**2)))
    predicted_open = dop_open["PDOP"] * sigma_uere
    predicted_poor = dop_poor["PDOP"] * sigma_uere

    fig4, (ax4a, ax4b, ax4c) = plt.subplots(1, 3, figsize=(15, 4.8))
    ax4a.scatter(errors_open[:, 0], errors_open[:, 1], s=10, alpha=0.35)
    ax4a.set_title(f"Open-sky geometry\nPDOP={dop_open['PDOP']:.2f}")
    ax4a.set_xlabel("East position error (m)")
    ax4a.set_ylabel("North position error (m)")
    ax4a.grid(True, alpha=0.3)
    ax4b.scatter(errors_poor[:, 0], errors_poor[:, 1], s=10, alpha=0.35)
    ax4b.set_title(f"Clustered geometry\nPDOP={dop_poor['PDOP']:.2f}")
    ax4b.set_xlabel("East position error (m)")
    ax4b.set_ylabel("North position error (m)")
    ax4b.grid(True, alpha=0.3)
    ax4c.boxplot([norm_open, norm_poor])
    ax4c.set_xticks([1, 2], ["Open sky", "Clustered"])
    ax4c.set_ylabel("3-D position-error magnitude (m)")
    ax4c.set_title("Position error distribution")
    ax4c.grid(True, axis="y", alpha=0.3)
    fig4.suptitle("Satellite geometry amplifies the same UERE", y=1.03)
    fig4.tight_layout()
    if save_figures:
        fig4.savefig(output_dir / "05_geometry_and_position_error.png",
                     dpi=180, bbox_inches="tight")

    # ------------------------------------------------------------------
    # Console summary
    # ------------------------------------------------------------------
    clock_error_1us = C_LIGHT * 1.0e-6
    print("\nGNSS Lecture 6 — GPS/GNSS error-source simulation")
    print("--------------------------------------------------")
    print(f"1 microsecond clock offset: {clock_error_1us:.2f} m of range")
    print(f"2 ns satellite-clock residual magnitude: {satellite_clock_range_magnitude:.3f} m")
    print(f"Example orbit-error LOS projection: {orbit_range_error_m:+.3f} m")
    print(f"Vertical TEC: {vertical_tec_tecu:.1f} TECU")
    print(f"First-order vertical L1 code delay: {iono_l1:.3f} m")
    print(f"First-order vertical L2 code delay: {iono_l2:.3f} m")
    print(f"L1 code ionosphere term: +{iono_l1:.3f} m")
    print(f"L1 carrier-phase ionosphere term: -{iono_l1:.3f} m")
    print(f"Dual-frequency ionosphere-free code error in this noisy example: "
          f"{code_if - geometric_range:+.3f} m")
    print(f"Illustrative UERE (RSS): {sigma_uere:.3f} m")
    print("\nGeometry comparison (same UERE for both cases):")
    print(f"  Open sky : PDOP={dop_open['PDOP']:.3f}, "
          f"Monte Carlo 3-D RMSE={rmse_open:.3f} m, "
          f"PDOP x UERE={predicted_open:.3f} m")
    print(f"  Clustered: PDOP={dop_poor['PDOP']:.3f}, "
          f"Monte Carlo 3-D RMSE={rmse_poor:.3f} m, "
          f"PDOP x UERE={predicted_poor:.3f} m")
    if save_figures:
        print(f"\nFigures saved in: {output_dir}")

    if show:
        plt.show()
    else:
        plt.close("all")

    return {
        "vertical_tec_tecu": vertical_tec_tecu,
        "iono_l1_m": iono_l1,
        "iono_l2_m": iono_l2,
        "ionosphere_free_error_m": code_if - geometric_range,
        "orbit_range_error_m": orbit_range_error_m,
        "satellite_clock_range_magnitude": satellite_clock_range_magnitude,
        "sigma_uere_m": sigma_uere,
        "dop_open": dop_open,
        "dop_poor": dop_poor,
        "rmse_open_m": rmse_open,
        "rmse_poor_m": rmse_poor,
        "predicted_open_m": predicted_open,
        "predicted_poor_m": predicted_poor,
    }


if __name__ == "__main__":
    run_simulation()
