# GPS / GNSS — Lecture 5: Realistic Educational Simulation

A MATLAB + Python companion project for **GPS Structure & Signals** (Sections 3.2–3.3 in the supplied lecture PDF). The project combines a nominal GPS-like constellation, a GPS L1 C/A ranging-code demonstration, a simplified receiver acquisition experiment, pseudorange-based PVT estimation, and a dual-frequency ionosphere-free comparison.

## What is simulated?

| Lecture topic | Simulation component | Main output |
|---|---|---|
| Space, control and user segments | Three-segment architecture diagram and system-level data flow | `01_three_gps_segments.png` |
| Nominal GPS constellation | 24 primary slots in six orbital planes, 55° inclination, 20,200 km nominal altitude, 26,560 km orbital radius | `02_gps_constellation_3d.png`, `gps_constellation_animation.gif` |
| User segment and satellite visibility | ECEF receiver position, 10° elevation mask, azimuth/elevation and sky plot | `03_skyplot_visibility.png` |
| PRN code versus navigation message | GPS L1 C/A PRN-1 sequence (1,023 chips / 1 ms) and a 50-bit/s navigation-bit timeline (20 ms/bit) | `04_ca_code_vs_navigation_message.png` |
| Signal acquisition | Complex-baseband PRN-1 signal with injected Doppler and code delay; FFT-based Doppler/code-phase search | `05_acquisition_doppler_codephase.png` |
| Position, velocity and time concept | Static-receiver position and clock solution from code pseudoranges; L1 versus dual-frequency ionosphere-free combination | `06_pvt_error_pdop.png`, `pvt_time_series.csv` |
| Traditional and modern civil signals | L1, L2/L2C and L5 frequency comparison; L1C noted in the L1 band | `07_gps_signal_frequencies.png` |

The constellation parameters follow the **nominal 24-slot baseline** introduced in the lecture. They are not intended to represent the number of currently active GPS satellites. The lecture explicitly distinguishes the baseline architecture from the current active constellation.

## Project structure

```text
GNSS_L5_Realistic_Simulation/
├── README.md
├── YT_DEMO_GUIDE.md
├── MODEL_NOTES.md
├── Python/
│   ├── gnss_l5_simulation.py
│   ├── GNSS_L5_Realistic_Simulation.ipynb
│   └── requirements.txt
├── MATLAB/
│   └── GNSS_L5_Realistic_Simulation.m
└── Results/
    ├── *.png
    ├── gps_constellation_animation.gif
    ├── *.csv
    └── simulation_summary.txt
```

## Run the Python simulation

From the project root:

```bash
python -m pip install -r Python/requirements.txt
python Python/gnss_l5_simulation.py
```

The default run simulates 750 one-second epochs (12.5 minutes) and writes plots, a constellation GIF, CSV data and a summary to `Results/`.

To change the duration or skip the animation:

```bash
python Python/gnss_l5_simulation.py --duration 1800
python Python/gnss_l5_simulation.py --no-animation
```

Run the notebook with Jupyter:

```bash
jupyter notebook Python/GNSS_L5_Realistic_Simulation.ipynb
```

The notebook imports the Python simulation module and regenerates the figures and data.

## Run the MATLAB simulation

Open MATLAB and run:

```matlab
run('MATLAB/GNSS_L5_Realistic_Simulation.m')
```

The MATLAB script uses base MATLAB functions and writes its outputs to `MATLAB/Results/`. MATLAB R2019b or later is recommended. The script includes local functions at the end of the file.

## Important model assumptions

- The constellation is an **illustrative circular-orbit, Walker-like 24-slot model**: six planes, four satellites per plane, 55° inclination and 60° plane spacing. Inter-plane phasing is selected for demonstration; this is not a current broadcast almanac or a high-fidelity orbit determination product.
- Satellite positions are propagated in ECI and transformed to ECEF. The pseudorange model includes a transmit-time approximation and an Earth-rotation correction during signal flight.
- The example receiver is static at 35.70° N, 51.40° E and 1,200 m altitude. Change `lat_deg`, `lon_deg`, `h_m` in Python or `latDeg`, `lonDeg`, `hM` in MATLAB to use another test point.
- The receiver tracks satellites above a 10° elevation mask. The code pseudorange includes synthetic receiver clock bias, satellite clock residuals, orbit residuals, first-order ionospheric delay, simplified tropospheric delay, multipath and measurement noise.
- The dual-frequency combination uses L1 and L2 frequencies to remove the first-order ionospheric term. The noise is amplified by the ionosphere-free combination, as it is in real measurements.
- The signal acquisition example generates a standard 1,023-chip GPS C/A PRN sequence for PRN 1 and uses a simplified 1-ms complex-baseband signal. The acquisition experiment is a teaching model, not a full RF/IF front end.
- The navigation-bit plot illustrates 50 bit/s and 20 ms per bit. It does not synthesize the complete 1,500-bit legacy LNAV frame or decode the full 25-frame / 12.5-minute message cycle.

## What is intentionally not modeled

This project does not implement a certified or ICD-compliant GPS receiver, current live satellite ephemerides, a full broadcast almanac, real control-segment station data, full Klobuchar/NeQuick atmospheric corrections, encrypted P(Y) generation, the detailed L2C/L5/L1C spreading-code structures, carrier-phase ambiguity resolution, a full navigation-message decoder, or a velocity filter. Doppler is demonstrated in the acquisition experiment; the PVT section estimates receiver position and clock bias from code pseudoranges.

## Reproducibility

Both code implementations use a fixed random seed for repeatable synthetic noise. The generated CSV files can be used in MATLAB, Python, Excel or other plotting tools.

## Source alignment

The implementation is based on the supplied `L5-GNSS.pdf`, especially its discussion of:

- the three GPS segments;
- the nominal six-plane constellation geometry;
- monitoring stations, master control station and uploaded navigation data;
- receiver acquisition/tracking and code, phase and Doppler observables;
- traditional L1/L2 signals and the 50-bit/s navigation message;
- PRN code, ephemeris, almanac and clock/health data;
- modern civil signals L2C, L5 and L1C.

The slide reference list also points to Noureldin et al. (2013), GPS.gov, ESA Navipedia and the FAA augmentation-system material.
