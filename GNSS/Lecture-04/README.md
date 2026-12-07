# GNSS Lecture 4 — GPS Observables

## Files
- `GNSS_L4_Observables.m` — integrated MATLAB implementation of pseudorange least-squares positioning, carrier-phase ambiguity, Doppler/range-rate, animated observable histories, and a call to the 3D constellation function.
- `GNSS_L4_3D_Constellation.m` — standalone MATLAB function for an animated 3D Earth / 24-satellite / receiver scene.
- `GNSS_L4_Observables.ipynb` — Jupyter implementation with inline 2D and 3D animations.

## Run
### MATLAB
Place both MATLAB files in the same folder and add that folder to the MATLAB path. Open `GNSS_L4_Observables.m` and press **Run**. It creates the animated 2D observable histories and calls `GNSS_L4_3D_Constellation()` for the 3D scene.

You can also run the 3D visualization independently by typing `GNSS_L4_3D_Constellation` in the MATLAB Command Window. It animates 24 illustrative satellites in six circular orbital planes, a receiver rotating with Earth, orbital trails, and line-of-sight links for satellites above a 5-degree elevation mask.

To export the 3D animation as MP4, set `recordVideo = true` near the end of `GNSS_L4_3D_Constellation.m`. The MATLAB installation must support the MPEG-4 `VideoWriter` profile.

MATLAB R2019b or later is recommended for the integrated script (`tiledlayout`, `vecnorm`, and graphics features).

### Python / Jupyter
Install the basic packages:
```bash
python -m pip install numpy matplotlib jupyter
```
Open the notebook with:
```bash
jupyter lab
```
Run all cells. The animations are rendered inline as HTML/JavaScript.

## Model conventions
Code pseudorange:
`rho = r + c*dt_receiver - c*dt_satellite + I + T + noise`

Carrier phase expressed in meters:
`Phi = r + c*dt_receiver - c*dt_satellite - I + T + lambda*N + noise`

Doppler:
`f_D = -range_rate/lambda`

## Simulation scope
All measurements and satellite states are synthetic. The 3D MATLAB scene uses simplified circular Keplerian orbits and a spherical Earth; it is not an operational GPS constellation model and does not read broadcast ephemerides or RINEX observations. The Python notebook uses its own synthetic illustration.
