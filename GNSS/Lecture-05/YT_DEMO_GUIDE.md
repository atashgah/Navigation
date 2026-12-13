# YouTube demonstration guide — Lecture 5

Suggested video title: **GPS Structure & Signals | 3D Constellation, C/A Code Acquisition and Positioning (MATLAB + Python)**

## Suggested 10–12 minute flow

| Time | On-screen material | Narration focus |
|---|---|---|
| 0:00–0:45 | `01_three_gps_segments.png` | Introduce the space, control and user segments. Explain that navigation depends on all three. |
| 0:45–2:15 | `02_gps_constellation_3d.png` then `gps_constellation_animation.gif` | Show the six orbital planes, 24 nominal slots, 55° inclination and approximately 12-hour orbital period. Emphasize that this is the nominal baseline model, not a live satellite count. |
| 2:15–3:15 | `03_skyplot_visibility.png` | Explain azimuth, elevation, the 10° mask and why geometry determines which satellites contribute to a solution. |
| 3:15–4:45 | `04_ca_code_vs_navigation_message.png` | Contrast the 1-ms C/A code epoch with the 20-ms navigation bit. Explain PRN ranging code versus navigation data. |
| 4:45–6:15 | `05_acquisition_doppler_codephase.png` | Walk through the synthetic I/Q signal and the two-dimensional Doppler/code-phase search. Point out the recovered PRN peak. |
| 6:15–8:00 | `06_pvt_error_pdop.png` | Explain pseudorange formation, receiver clock bias, WLS position solution and PDOP. Compare L1 with the dual-frequency ionosphere-free combination. |
| 8:00–9:00 | `07_gps_signal_frequencies.png` | Review L1, L2/L2C and L5, then explain the role of L1C as a modern civil signal. |
| 9:00–10:30 | Python notebook and MATLAB script | Show that the same system-level experiment can be reproduced in Python/Jupyter and MATLAB. Point viewers to the GitHub folder. |

## Suggested visual sequence

1. Start with the three-segment architecture.
2. Play the constellation GIF while discussing orbital planes and geometry.
3. Move from skyplot to signal-level code acquisition.
4. Finish with PVT error and signal-frequency comparisons.

## Reproducibility note for the video

The plotted results are generated from a deterministic educational simulation with synthetic noise and a nominal circular-orbit constellation. They are not live GPS measurements. Mention this briefly when presenting the accuracy results.

## Suggested closing

The key idea is that the PRN code enables ranging and satellite identification, navigation data provides orbit and clock information, and the receiver combines measurements from multiple satellites to estimate position and time.
