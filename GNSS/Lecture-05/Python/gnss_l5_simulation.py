"""Educational GPS/GNSS system-level simulation for Lecture 5.

Implements a nominal 24-slot / 6-plane GPS-like constellation, GPS L1 C/A
PRN generation, a simplified complex-baseband acquisition experiment,
code-pseudorange observables, dual-frequency ionosphere-free combination,
and weighted least-squares PVT estimation.

This is an educational simulation, not an ICD-compliant GPS receiver or a
replacement for broadcast ephemerides and real receiver measurements.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# ---------------------------------------------------------------------------
# Constants and GPS signal parameters
# ---------------------------------------------------------------------------
C = 299_792_458.0                       # speed of light, m/s
MU_EARTH = 3.986004418e14                # Earth's gravitational parameter, m^3/s^2
R_EARTH = 6_378_137.0                    # WGS-84 semi-major axis, m
OMEGA_E = 7.2921151467e-5                # Earth rotation rate, rad/s
F_L1 = 1575.42e6
F_L2 = 1227.60e6
F_L5 = 1176.45e6
CA_CHIP_RATE = 1.023e6
NAV_BIT_RATE = 50.0
CA_CHIPS_PER_EPOCH = 1023

# Standard GPS C/A G2 tap pairs for PRN 1--32.
G2_TAPS = {
    1: (2, 6), 2: (3, 7), 3: (4, 8), 4: (5, 9), 5: (1, 9), 6: (2, 10),
    7: (1, 8), 8: (2, 9), 9: (3, 10), 10: (2, 3), 11: (3, 4), 12: (5, 6),
    13: (6, 7), 14: (7, 8), 15: (8, 9), 16: (9, 10), 17: (1, 4),
    18: (2, 5), 19: (3, 6), 20: (4, 7), 21: (5, 8), 22: (6, 9),
    23: (1, 3), 24: (4, 6), 25: (5, 7), 26: (6, 8), 27: (7, 9),
    28: (8, 10), 29: (1, 6), 30: (2, 7), 31: (3, 8), 32: (4, 9),
}


def ca_code(prn: int) -> np.ndarray:
    """Generate one 1023-chip GPS L1 C/A sequence (+1/-1), PRN 1--32."""
    if prn not in G2_TAPS:
        raise ValueError("This demo supports GPS C/A PRNs 1 through 32.")
    g1 = np.ones(10, dtype=np.int8)
    g2 = np.ones(10, dtype=np.int8)
    tap_a, tap_b = G2_TAPS[prn]
    bits = np.empty(CA_CHIPS_PER_EPOCH, dtype=np.int8)
    for k in range(CA_CHIPS_PER_EPOCH):
        g1_out = g1[9]
        g2_out = g2[tap_a - 1] ^ g2[tap_b - 1]
        bits[k] = g1_out ^ g2_out
        g1_feedback = g1[2] ^ g1[9]
        g2_feedback = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1[1:] = g1[:-1]
        g2[1:] = g2[:-1]
        g1[0] = g1_feedback
        g2[0] = g2_feedback
    # BPSK convention: binary 0 -> +1, binary 1 -> -1.
    return 1.0 - 2.0 * bits.astype(float)


def geodetic_to_ecef(lat_deg: float, lon_deg: float, h_m: float) -> np.ndarray:
    """WGS-84 geodetic latitude/longitude/height to ECEF XYZ."""
    a = 6378137.0
    f = 1.0 / 298.257223563
    e2 = f * (2.0 - f)
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    n = a / np.sqrt(1.0 - e2 * np.sin(lat) ** 2)
    return np.array([
        (n + h_m) * np.cos(lat) * np.cos(lon),
        (n + h_m) * np.cos(lat) * np.sin(lon),
        (n * (1.0 - e2) + h_m) * np.sin(lat),
    ])


def enu_rotation(lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rotation matrix mapping ECEF differences into local East/North/Up."""
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    sl, cl = np.sin(lat), np.cos(lat)
    so, co = np.sin(lon), np.cos(lon)
    return np.array([
        [-so, co, 0.0],
        [-sl * co, -sl * so, cl],
        [cl * co, cl * so, sl],
    ])


# ---------------------------------------------------------------------------
# Nominal GPS constellation: 24 primary slots in six orbital planes
# ---------------------------------------------------------------------------
def constellation_parameters() -> Dict[str, float]:
    radius = 26_560_000.0
    return {
        "orbit_radius_m": radius,
        "altitude_m": radius - R_EARTH,
        "inclination_deg": 55.0,
        "planes": 6,
        "satellites_per_plane": 4,
        "nominal_slots": 24,
        "period_s": 2.0 * np.pi * np.sqrt(radius ** 3 / MU_EARTH),
        "walker_phase_parameter": 1,
    }


def satellite_eci(t_s: float, sat_index: int) -> np.ndarray:
    """Circular-orbit ECI position for a 24-slot, six-plane Walker-like model."""
    prm = constellation_parameters()
    plane = sat_index // 4
    slot = sat_index % 4
    radius = prm["orbit_radius_m"]
    inc = np.deg2rad(prm["inclination_deg"])
    raan = np.deg2rad(60.0 * plane)
    n = np.sqrt(MU_EARTH / radius ** 3)
    # Illustrative inter-plane phasing; not a current operational almanac.
    u0 = 2.0 * np.pi * slot / 4.0 + 2.0 * np.pi * plane / 24.0
    u = n * t_s + u0
    x_orb = radius * np.cos(u)
    y_orb = radius * np.sin(u)
    x_inc = x_orb
    y_inc = y_orb * np.cos(inc)
    z_inc = y_orb * np.sin(inc)
    return np.array([
        x_inc * np.cos(raan) - y_inc * np.sin(raan),
        x_inc * np.sin(raan) + y_inc * np.cos(raan),
        z_inc,
    ])


def satellite_ecef(t_s: float, sat_index: int) -> np.ndarray:
    """Convert the satellite's ECI position to ECEF at the requested epoch."""
    r_eci = satellite_eci(t_s, sat_index)
    theta = OMEGA_E * t_s
    cth, sth = np.cos(theta), np.sin(theta)
    return np.array([
        cth * r_eci[0] + sth * r_eci[1],
        -sth * r_eci[0] + cth * r_eci[1],
        r_eci[2],
    ])


def constellation_ecef(t_s: float) -> np.ndarray:
    return np.vstack([satellite_ecef(t_s, k) for k in range(24)])


def azimuth_elevation(receiver_ecef: np.ndarray, sat_ecef: np.ndarray,
                       lat_deg: float, lon_deg: float) -> Tuple[float, float]:
    enu = enu_rotation(lat_deg, lon_deg) @ (sat_ecef - receiver_ecef)
    east, north, up = enu
    az = np.arctan2(east, north) % (2.0 * np.pi)
    el = np.arctan2(up, np.hypot(east, north))
    return float(az), float(el)


def earth_rotation_to_receive_frame(sat_tx_ecef: np.ndarray, flight_time_s: float) -> np.ndarray:
    """Rotate transmit-epoch ECEF coordinates into the receive-epoch ECEF frame."""
    ang = OMEGA_E * flight_time_s
    ca, sa = np.cos(ang), np.sin(ang)
    return np.array([
        ca * sat_tx_ecef[0] + sa * sat_tx_ecef[1],
        -sa * sat_tx_ecef[0] + ca * sat_tx_ecef[1],
        sat_tx_ecef[2],
    ])


# ---------------------------------------------------------------------------
# User segment: synthetic code pseudoranges and PVT
# ---------------------------------------------------------------------------
def weighted_least_squares(sat_xyz: np.ndarray, pseudorange: np.ndarray,
                           elevations: np.ndarray, x0: np.ndarray) -> Tuple[np.ndarray, float]:
    """Estimate [receiver X,Y,Z, receiver clock bias in metres]."""
    x = x0[:3].astype(float).copy()
    cb = float(x0[3])
    for _ in range(12):
        delta = sat_xyz - x[None, :]
        ranges = np.linalg.norm(delta, axis=1)
        los = delta / ranges[:, None]
        h = np.column_stack((-los, np.ones(len(ranges))))
        predicted = ranges + cb
        residual = pseudorange - predicted
        # Elevation-dependent weighting; low-elevation observations are noisier.
        sigma = 1.0 + 2.0 / np.maximum(np.sin(elevations), 0.12)
        sw = 1.0 / sigma
        hw = h * sw[:, None]
        rw = residual * sw
        dx, *_ = np.linalg.lstsq(hw, rw, rcond=None)
        x += dx[:3]
        cb += dx[3]
        if np.linalg.norm(dx[:3]) < 1e-4 and abs(dx[3]) < 1e-4:
            break
    return np.r_[x, cb], float(np.linalg.norm(dx))


def simulate_pvt(duration_s: int = 750, seed: int = 7) -> Dict[str, np.ndarray]:
    """Simulate L1 and dual-frequency GPS-like code PVT for a static receiver."""
    rng = np.random.default_rng(seed)
    # A configurable example location, close to Tehran for lecture visualization.
    lat_deg, lon_deg, h_m = 35.70, 51.40, 1200.0
    receiver_true = geodetic_to_ecef(lat_deg, lon_deg, h_m)
    n_epochs = duration_s
    times = np.arange(n_epochs, dtype=float)
    sat_clock_m = rng.normal(0.0, 1.0, 24)   # residual satellite-clock error (metres)
    sat_orbit_err = rng.normal(0.0, 0.7, (24, 3))  # residual broadcast orbit error (m)

    rows = []
    snapshot = None
    initial = np.r_[receiver_true + np.array([250.0, -180.0, 120.0]), 0.0]

    for t in times:
        sat_rows, elevs, azs, ids = [], [], [], []
        ranges, ionos, tropos, orbit_terms = [], [], [], []
        for k in range(24):
            # One light-time iteration is sufficient for this educational model.
            sat_rx_approx = satellite_ecef(t, k)
            tau = np.linalg.norm(sat_rx_approx - receiver_true) / C
            sat_tx = satellite_ecef(t - tau, k)
            sat_rx_frame = earth_rotation_to_receive_frame(sat_tx, tau)
            az, el = azimuth_elevation(receiver_true, sat_rx_frame, lat_deg, lon_deg)
            if el < np.deg2rad(10.0):
                continue
            rho = np.linalg.norm(sat_rx_frame - receiver_true)
            slant = sat_rx_frame - receiver_true
            u = slant / rho
            # Simplified thin-shell mapping function (ionosphere shell at 350 km).
            mapping = 1.0 / np.sqrt(1.0 - (R_EARTH * np.cos(el) / (R_EARTH + 350_000.0)) ** 2)
            iono_l1 = (7.0 + 0.6 * np.sin(2.0 * np.pi * t / 300.0 + 0.2 * k)) * mapping
            # Simplified hydrostatic troposphere model with elevation mapping.
            tropo = 2.3 / max(np.sin(el), 0.08)
            orbit_term = float(np.dot(u, sat_orbit_err[k]))
            sat_rows.append(sat_rx_frame)
            elevs.append(el)
            azs.append(az)
            ids.append(k + 1)
            ranges.append(rho)
            ionos.append(iono_l1)
            tropos.append(tropo)
            orbit_terms.append(orbit_term)

        sat_rows = np.asarray(sat_rows)
        elevs = np.asarray(elevs)
        azs = np.asarray(azs)
        ids = np.asarray(ids, dtype=int)
        if len(ids) < 4:
            continue
        ranges = np.asarray(ranges)
        ionos = np.asarray(ionos)
        tropos = np.asarray(tropos)
        orbit_terms = np.asarray(orbit_terms)
        receiver_clock_m = 75.0 + 0.12 * t + 2.0 * np.sin(2.0 * np.pi * t / 180.0)
        multipath_sigma = 0.25 + 1.0 * np.exp(-np.rad2deg(elevs) / 18.0)
        common = ranges + receiver_clock_m - sat_clock_m[ids - 1] + tropos + orbit_terms
        noise_l1 = rng.normal(0.0, 1.2, len(ids))
        noise_l2 = rng.normal(0.0, 1.2, len(ids))
        multipath = rng.normal(0.0, multipath_sigma)
        p_l1 = common + ionos + multipath + noise_l1
        iono_l2 = ionos * (F_L1 / F_L2) ** 2
        p_l2 = common + iono_l2 + multipath + noise_l2
        # First-order ionosphere-free combination, P_IF = (f1^2 P1 - f2^2 P2)/(f1^2-f2^2).
        p_if = (F_L1 ** 2 * p_l1 - F_L2 ** 2 * p_l2) / (F_L1 ** 2 - F_L2 ** 2)

        sol_l1, _ = weighted_least_squares(sat_rows, p_l1, elevs, initial)
        sol_if, _ = weighted_least_squares(sat_rows, p_if, elevs, initial)
        err_l1 = sol_l1[:3] - receiver_true
        err_if = sol_if[:3] - receiver_true
        # Geometry-only DOP from the visible satellite line-of-sight matrix.
        delta = sat_rows - receiver_true[None, :]
        los = delta / np.linalg.norm(delta, axis=1)[:, None]
        g = np.column_stack((-los, np.ones(len(ids))))
        q = np.linalg.pinv(g.T @ g)
        pdop = float(np.sqrt(np.trace(q[:3, :3])))

        rows.append((t, len(ids), pdop, np.linalg.norm(err_l1), np.linalg.norm(err_if),
                     err_l1[0], err_l1[1], err_l1[2], err_if[0], err_if[1], err_if[2],
                     sol_l1[3], sol_if[3]))
        if t == 0:
            snapshot = {
                "ids": ids, "sat_xyz": sat_rows, "az": azs, "el": elevs,
                "p_l1": p_l1, "p_l2": p_l2, "p_if": p_if,
                "lat": lat_deg, "lon": lon_deg, "receiver": receiver_true,
            }

    data = np.asarray(rows, dtype=float)
    names = ["time_s", "visible_satellites", "PDOP", "L1_3D_error_m", "IF_3D_error_m",
             "L1_error_X_m", "L1_error_Y_m", "L1_error_Z_m",
             "IF_error_X_m", "IF_error_Y_m", "IF_error_Z_m",
             "L1_receiver_clock_bias_m", "IF_receiver_clock_bias_m"]
    return {"data": data, "columns": np.array(names), "snapshot": snapshot,
            "receiver_true": receiver_true, "lat_deg": np.array([lat_deg]),
            "lon_deg": np.array([lon_deg]), "height_m": np.array([h_m])}


# ---------------------------------------------------------------------------
# Receiver front-end demonstration: PRN code, Doppler and acquisition
# ---------------------------------------------------------------------------
def acquire_ca_signal(prn: int = 1, seed: int = 11) -> Dict[str, np.ndarray | float | int]:
    """Generate a 1-ms complex baseband C/A signal and perform a Doppler/code search."""
    rng = np.random.default_rng(seed)
    samples_per_chip = 4
    fs = CA_CHIP_RATE * samples_per_chip
    code = ca_code(prn)
    code_samples = np.repeat(code, samples_per_chip)
    n = len(code_samples)
    t = np.arange(n) / fs
    true_doppler = 1750.0
    true_delay_samples = 613
    clean = 1.0 * np.roll(code_samples, true_delay_samples) * np.exp(1j * 2.0 * np.pi * true_doppler * t)
    noise = 0.72 * (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2.0)
    rx = clean + noise

    doppler_bins = np.arange(-5000.0, 5000.1, 250.0)
    code_fft_conj = np.conj(np.fft.fft(code_samples))
    corr_map = np.empty((len(doppler_bins), n), dtype=float)
    for i, fd in enumerate(doppler_bins):
        wiped = rx * np.exp(-1j * 2.0 * np.pi * fd * t)
        corr = np.fft.ifft(np.fft.fft(wiped) * code_fft_conj)
        corr_map[i] = np.abs(corr)
    best_i, best_sample = np.unravel_index(np.argmax(corr_map), corr_map.shape)
    # Compress the 4-sample/chip axis for a clean 1023-chip heatmap.
    heatmap = corr_map.reshape(len(doppler_bins), CA_CHIPS_PER_EPOCH, samples_per_chip).max(axis=2)
    peak = float(corr_map[best_i, best_sample])
    ratio = peak / (float(np.mean(corr_map)) + 1e-12)
    return {
        "rx": rx, "code_samples": code_samples, "fs": fs, "t": t,
        "doppler_bins": doppler_bins, "heatmap": heatmap,
        "estimated_doppler_hz": float(doppler_bins[best_i]),
        "estimated_code_phase_chips": float(best_sample / samples_per_chip),
        "true_doppler_hz": true_doppler,
        "true_code_phase_chips": true_delay_samples / samples_per_chip,
        "peak_to_mean": ratio, "prn": prn,
    }


# ---------------------------------------------------------------------------
# Visualizations and outputs
# ---------------------------------------------------------------------------
def _savefig(path: Path) -> None:
    plt.tight_layout()
    plt.savefig(path, dpi=180, bbox_inches="tight")
    plt.close()


def plot_segments_diagram(out: Path) -> None:
    fig, ax = plt.subplots(figsize=(12, 5.8))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 6)
    ax.axis("off")
    boxes = [
        (0.45, 2.1, 3.1, 2.5, "SPACE SEGMENT", "24-slot nominal model\nBroadcast PRN ranging codes\nNavigation data: orbit + clock", "#dceeff"),
        (4.45, 2.1, 3.1, 2.5, "CONTROL SEGMENT", "Monitor orbit and clock\nEstimate corrections / health\nUpload navigation data", "#e6f5e9"),
        (8.45, 2.1, 3.1, 2.5, "USER SEGMENT", "Acquire and track signals\nForm code / phase / Doppler\nEstimate position, velocity, time", "#fff0d8"),
    ]
    for x, y, w, h, title, body, color in boxes:
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.16,rounding_size=0.12",
                               linewidth=1.8, edgecolor="#24476b", facecolor=color)
        ax.add_patch(patch)
        ax.text(x + w / 2, y + h - 0.48, title, ha="center", va="center", fontsize=12,
                fontweight="bold", color="#123b63")
        ax.text(x + w / 2, y + 0.93, body, ha="center", va="center", fontsize=10.5,
                linespacing=1.55, color="#243746")
    ax.add_patch(FancyArrowPatch((3.65, 3.65), (4.32, 3.65), arrowstyle="-|>", mutation_scale=18,
                                 linewidth=2, color="#24476b"))
    ax.add_patch(FancyArrowPatch((7.65, 3.65), (8.32, 3.65), arrowstyle="-|>", mutation_scale=18,
                                 linewidth=2, color="#24476b"))
    ax.text(4.0, 4.05, "measure", ha="center", fontsize=9, color="#24476b")
    ax.text(8.0, 4.05, "broadcast", ha="center", fontsize=9, color="#24476b")
    ax.text(6, 5.35, "GPS SYSTEM ARCHITECTURE — THREE INTERDEPENDENT SEGMENTS",
            ha="center", fontsize=14, fontweight="bold", color="#123b63")
    ax.text(6, 0.85, "The receiver turns satellite radio measurements into a PVT solution.",
            ha="center", fontsize=11, color="#333333")
    _savefig(out / "01_three_gps_segments.png")


def plot_constellation(out: Path) -> None:
    prm = constellation_parameters()
    radius_km = prm["orbit_radius_m"] / 1000.0
    earth_km = R_EARTH / 1000.0
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")
    u = np.linspace(0, 2 * np.pi, 48)
    v = np.linspace(0, np.pi, 28)
    xe = earth_km * np.outer(np.cos(u), np.sin(v))
    ye = earth_km * np.outer(np.sin(u), np.sin(v))
    ze = earth_km * np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xe, ye, ze, color="#6fa8dc", alpha=0.42, linewidth=0, shade=True)
    # Six orbital-plane traces.
    for p in range(6):
        pts = np.vstack([satellite_eci(0.0, p * 4 + (q % 4)) for q in range(4)])
        # Draw a complete orbit in the same plane.
        inc = np.deg2rad(55.0)
        raan = np.deg2rad(60.0 * p)
        uu = np.linspace(0, 2 * np.pi, 240)
        xx = radius_km * np.cos(uu)
        yy = radius_km * np.sin(uu) * np.cos(inc)
        zz = radius_km * np.sin(uu) * np.sin(inc)
        xp = xx * np.cos(raan) - yy * np.sin(raan)
        yp = xx * np.sin(raan) + yy * np.cos(raan)
        ax.plot(xp, yp, zz, linewidth=1.05, alpha=0.72)
    sats = np.vstack([satellite_eci(0.0, k) for k in range(24)]) / 1000.0
    ax.scatter(sats[:, 0], sats[:, 1], sats[:, 2], s=34, c="#d62728", marker="o", label="GPS-like satellites")
    receiver = geodetic_to_ecef(35.70, 51.40, 1200.0) / 1000.0
    ax.scatter(*receiver, s=75, c="#2ca02c", marker="^", label="Example receiver")
    ax.set_title("Nominal GPS-like constellation: 24 slots in 6 orbital planes", pad=18, fontsize=13)
    ax.set_xlabel("ECI X (km)")
    ax.set_ylabel("ECI Y (km)")
    ax.set_zlabel("ECI Z (km)")
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlim(-29000, 29000); ax.set_ylim(-29000, 29000); ax.set_zlim(-29000, 29000)
    ax.legend(loc="upper left", fontsize=8)
    _savefig(out / "02_gps_constellation_3d.png")


def make_constellation_animation(out: Path) -> None:
    prm = constellation_parameters()
    radius_km = prm["orbit_radius_m"] / 1000.0
    earth_km = R_EARTH / 1000.0
    fig = plt.figure(figsize=(10, 7.2))
    ax = fig.add_subplot(111, projection="3d")
    u = np.linspace(0, 2 * np.pi, 42)
    v = np.linspace(0, np.pi, 24)
    xe = earth_km * np.outer(np.cos(u), np.sin(v))
    ye = earth_km * np.outer(np.sin(u), np.sin(v))
    ze = earth_km * np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xe, ye, ze, color="#6fa8dc", alpha=0.45, linewidth=0)
    for p in range(6):
        inc = np.deg2rad(55.0); raan = np.deg2rad(60.0 * p)
        uu = np.linspace(0, 2 * np.pi, 180)
        xx = radius_km * np.cos(uu); yy = radius_km * np.sin(uu) * np.cos(inc)
        zz = radius_km * np.sin(uu) * np.sin(inc)
        ax.plot(xx * np.cos(raan) - yy * np.sin(raan),
                xx * np.sin(raan) + yy * np.cos(raan), zz, linewidth=0.8, alpha=0.55)
    pts = np.vstack([satellite_eci(0.0, k) for k in range(24)]) / 1000.0
    scat = ax.scatter(pts[:, 0], pts[:, 1], pts[:, 2], s=32, c="#d62728")
    ax.set_xlim(-29000, 29000); ax.set_ylim(-29000, 29000); ax.set_zlim(-29000, 29000)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("ECI X (km)"); ax.set_ylabel("ECI Y (km)"); ax.set_zlabel("ECI Z (km)")
    def update(frame: int):
        t = frame * prm["period_s"] / 24.0
        p = np.vstack([satellite_eci(t, k) for k in range(24)]) / 1000.0
        scat._offsets3d = (p[:, 0], p[:, 1], p[:, 2])
        ax.set_title(f"GPS-like constellation propagation — t = {t/3600:.2f} h", pad=16)
        return scat,
    ani = FuncAnimation(fig, update, frames=24, interval=250, blit=False)
    ani.save(out / "gps_constellation_animation.gif", writer=PillowWriter(fps=5), dpi=105)
    plt.close(fig)


def plot_skyplot_and_visibility(out: Path, pvt: Dict[str, np.ndarray]) -> None:
    snap = pvt["snapshot"]
    el_deg = np.rad2deg(snap["el"])
    az_deg = np.rad2deg(snap["az"])
    fig = plt.figure(figsize=(12, 5.2))
    ax = fig.add_subplot(121, projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 90)
    ax.set_yticks([0, 30, 60, 80])
    ax.set_yticklabels(["90°", "60°", "30°", "10°"])
    ax.scatter(np.deg2rad(az_deg), 90.0 - el_deg, s=58, c=el_deg, cmap="viridis", edgecolor="black", linewidth=0.4)
    for prn, az, el in zip(snap["ids"], az_deg, el_deg):
        ax.text(np.deg2rad(az), 90.0 - el - 4.0, f"G{prn:02d}", fontsize=7, ha="center")
    ax.set_title("Visible satellites at t = 0 s\n(10° elevation mask)", pad=18)
    ax2 = fig.add_subplot(122)
    ax2.bar(np.arange(len(el_deg)), el_deg, color="#4c9f70")
    ax2.axhline(10, color="#c43c39", linestyle="--", label="10° mask")
    ax2.set_xticks(np.arange(len(el_deg)))
    ax2.set_xticklabels([f"G{i:02d}" for i in snap["ids"]], rotation=45)
    ax2.set_ylabel("Elevation (degrees)")
    ax2.set_title(f"Tracked satellite elevation ({len(el_deg)} visible)")
    ax2.grid(axis="y", alpha=0.25)
    ax2.legend()
    _savefig(out / "03_skyplot_visibility.png")


def plot_code_and_navigation_message(out: Path) -> None:
    code = ca_code(1)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 6.3), gridspec_kw={"height_ratios": [1.1, 1]})
    show_chips = 120
    chip_t_ms = np.arange(show_chips + 1) / CA_CHIP_RATE * 1e3
    ax1.step(chip_t_ms[:-1], code[:show_chips], where="post", linewidth=1.0, color="#245b9e")
    ax1.set_xlim(0, chip_t_ms[-1])
    ax1.set_ylim(-1.35, 1.35)
    ax1.set_ylabel("C/A chip")
    ax1.set_title("GPS L1 C/A ranging code — one PRN epoch contains 1,023 chips (1 ms)")
    ax1.grid(alpha=0.25)

    # Deterministic 50-bps navigation-bit example; each bit spans 20 C/A epochs.
    nav_bits = np.array([1, 0, 1, 1, 0, 0, 1, 0, 1, 0], dtype=int)
    bit_times = np.arange(len(nav_bits) + 1) / NAV_BIT_RATE
    bit_levels = 1.0 - 2.0 * nav_bits
    ax2.step(bit_times[:-1] * 1000.0, bit_levels, where="post", linewidth=2.0, color="#d07a25")
    for ms in np.arange(0, 201, 1):
        ax2.axvline(ms, color="#999999", alpha=0.09, linewidth=0.45)
    for ms in np.arange(0, 201, 20):
        ax2.axvline(ms, color="#245b9e", alpha=0.5, linewidth=0.8, linestyle="--")
    ax2.set_xlim(0, 200); ax2.set_ylim(-1.35, 1.35)
    ax2.set_xlabel("Time (ms)")
    ax2.set_ylabel("Navigation bit")
    ax2.set_title("Navigation data: 50 bit/s → 20 ms per bit; C/A code repeats every 1 ms")
    ax2.set_yticks([-1, 1], labels=["1", "0"])
    ax2.grid(axis="y", alpha=0.25)
    _savefig(out / "04_ca_code_vs_navigation_message.png")


def plot_acquisition(out: Path, acq: Dict[str, np.ndarray | float | int]) -> None:
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7.2), gridspec_kw={"height_ratios": [1, 1.5]})
    rx = acq["rx"]
    t_ms = acq["t"] * 1000.0
    ax1.plot(t_ms[:240], np.real(rx[:240]), linewidth=0.8, label="I component")
    ax1.plot(t_ms[:240], np.imag(rx[:240]), linewidth=0.8, alpha=0.7, label="Q component")
    ax1.set_xlabel("Time (ms)"); ax1.set_ylabel("Amplitude")
    ax1.set_title("Synthetic 1-ms complex-baseband GPS L1 C/A signal")
    ax1.grid(alpha=0.25); ax1.legend()
    extent = [0, 1023, acq["doppler_bins"][0], acq["doppler_bins"][-1]]
    im = ax2.imshow(acq["heatmap"], aspect="auto", origin="lower", extent=extent,
                    cmap="viridis")
    ax2.scatter([acq["estimated_code_phase_chips"]], [acq["estimated_doppler_hz"]],
                marker="x", s=100, linewidth=2.2, c="red", label="Acquisition peak")
    ax2.set_xlabel("Code phase (chips)"); ax2.set_ylabel("Doppler frequency (Hz)")
    ax2.set_title(f"PRN {acq['prn']} acquisition search: Doppler × code phase")
    ax2.legend(loc="upper right")
    fig.colorbar(im, ax=ax2, label="Correlation magnitude")
    _savefig(out / "05_acquisition_doppler_codephase.png")


def plot_pvt(out: Path, pvt: Dict[str, np.ndarray]) -> None:
    d = pvt["data"]
    t = d[:, 0]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7.1), sharex=True)
    ax1.plot(t, d[:, 3], label="Single-frequency L1", linewidth=1.5)
    ax1.plot(t, d[:, 4], label="Dual-frequency ionosphere-free", linewidth=1.5)
    ax1.set_ylabel("3D position error (m)")
    ax1.set_title("Static receiver PVT: code pseudorange solution")
    ax1.grid(alpha=0.25); ax1.legend()
    ax2.plot(t, d[:, 2], color="#6f4c9b", label="PDOP")
    ax2.set_ylabel("PDOP")
    ax2.set_xlabel("Simulation time (s)")
    ax2.grid(alpha=0.25)
    ax2b = ax2.twinx()
    ax2b.plot(t, d[:, 1], color="#d07a25", alpha=0.7, linestyle="--", label="Visible satellites")
    ax2b.set_ylabel("Visible satellites")
    lines = ax2.get_lines() + ax2b.get_lines()
    ax2.legend(lines, [line.get_label() for line in lines], loc="upper right")
    _savefig(out / "06_pvt_error_pdop.png")


def plot_signal_frequency_map(out: Path) -> None:
    fig, (ax, ax_note) = plt.subplots(1, 2, figsize=(12, 4.5),
                                     gridspec_kw={"width_ratios": [1.25, 1]})
    freqs = [("L5", F_L5 / 1e6, "Protected aeronautical band; wider-band signal design."),
             ("L2 / L2C", F_L2 / 1e6, "Second civil frequency; enables dual-frequency ionospheric correction."),
             ("L1 / L1C", F_L1 / 1e6, "Legacy L1 band plus improved modern civil design and interoperability.")]
    band_colors = ["#d17a22", "#3b8c6e", "#3569a8"]
    for i, (name, f, note) in enumerate(freqs):
        ax.hlines(i, f - 7, f + 7, linewidth=7, color=band_colors[i])
        ax.scatter([f], [i], s=65, zorder=3, color="black")
        ax.text(f, i + 0.16, f"{name}  {f:.2f} MHz", ha="center", va="bottom", fontsize=9)
        ax_note.text(0.02, 0.84 - i * 0.31, f"{name}: {note}", transform=ax_note.transAxes,
                     va="top", fontsize=10.5, wrap=True)
    ax.set_xlim(1125, 1625)
    ax.set_ylim(-0.45, 2.65)
    ax.set_yticks([])
    ax.set_xlabel("Frequency (MHz)")
    ax.set_title("Carrier frequencies")
    ax.grid(axis="x", alpha=0.25)
    ax_note.axis("off")
    ax_note.set_title("Purpose / feature", loc="left")
    fig.suptitle("GPS civil signal frequency plan discussed in the lecture", fontsize=13)
    _savefig(out / "07_gps_signal_frequencies.png")


def write_csv_outputs(out: Path, pvt: Dict[str, np.ndarray], acq: Dict[str, np.ndarray | float | int]) -> None:
    d = pvt["data"]
    with (out / "pvt_time_series.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(list(pvt["columns"]))
        writer.writerows(d.tolist())
    snap = pvt["snapshot"]
    with (out / "visible_satellite_snapshot.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["PRN", "Azimuth_deg", "Elevation_deg", "Pseudorange_L1_m", "Pseudorange_L2_m", "P_IF_m"])
        for row in zip(snap["ids"], np.rad2deg(snap["az"]), np.rad2deg(snap["el"]),
                       snap["p_l1"], snap["p_l2"], snap["p_if"]):
            writer.writerow([float(x) for x in row])
    with (out / "acquisition_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["PRN", "True_Doppler_Hz", "Estimated_Doppler_Hz", "True_Code_Phase_chips",
                         "Estimated_Code_Phase_chips", "Peak_to_Mean_Ratio"])
        writer.writerow([acq["prn"], acq["true_doppler_hz"], acq["estimated_doppler_hz"],
                         acq["true_code_phase_chips"], acq["estimated_code_phase_chips"], acq["peak_to_mean"]])


def run_all(output_dir: str | Path | None = None, make_animation: bool = True,
            duration_s: int = 750) -> Dict[str, object]:
    """Run all demonstrations and create plots / CSV files."""
    if output_dir is None:
        output = Path(__file__).resolve().parents[1] / "Results"
    else:
        output = Path(output_dir).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)

    pvt = simulate_pvt(duration_s=duration_s)
    acq = acquire_ca_signal(prn=1)
    plot_segments_diagram(output)
    plot_constellation(output)
    plot_skyplot_and_visibility(output, pvt)
    plot_code_and_navigation_message(output)
    plot_acquisition(output, acq)
    plot_pvt(output, pvt)
    plot_signal_frequency_map(output)
    write_csv_outputs(output, pvt, acq)
    if make_animation:
        make_constellation_animation(output)

    data = pvt["data"]
    summary = {
        "output_dir": str(output),
        "epochs": int(len(data)),
        "mean_visible_satellites": float(np.mean(data[:, 1])),
        "mean_PDOP": float(np.mean(data[:, 2])),
        "L1_3D_RMS_m": float(np.sqrt(np.mean(data[:, 3] ** 2))),
        "IF_3D_RMS_m": float(np.sqrt(np.mean(data[:, 4] ** 2))),
        "acquisition_true_doppler_Hz": float(acq["true_doppler_hz"]),
        "acquisition_estimated_doppler_Hz": float(acq["estimated_doppler_hz"]),
        "acquisition_true_code_phase_chips": float(acq["true_code_phase_chips"]),
        "acquisition_estimated_code_phase_chips": float(acq["estimated_code_phase_chips"]),
        "acquisition_peak_to_mean": float(acq["peak_to_mean"]),
    }
    with (output / "simulation_summary.txt").open("w", encoding="utf-8") as f:
        f.write("GPS / GNSS Lecture 5 simulation summary\n")
        f.write("======================================\n")
        for k, v in summary.items():
            if k != "output_dir":
                f.write(f"{k}: {v}\n")
        f.write("\nModel notes: nominal 24-slot circular-orbit constellation; simplified atmosphere;\n")
        f.write("synthetic clock/orbit residuals; GPS L1 C/A PRN acquisition at complex baseband.\n")
    return {"summary": summary, "pvt": pvt, "acquisition": acq}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=str, default=None, help="Output folder for plots and CSV files")
    parser.add_argument("--duration", type=int, default=750, help="PVT simulation duration in seconds")
    parser.add_argument("--no-animation", action="store_true", help="Skip GIF generation")
    args = parser.parse_args()
    result = run_all(args.output, make_animation=not args.no_animation, duration_s=args.duration)
    print("\nSimulation completed. Results:")
    for key, value in result["summary"].items():
        print(f"  {key}: {value}")


if __name__ == "__main__":
    main()
