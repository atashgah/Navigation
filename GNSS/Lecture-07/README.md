# GNSS Lecture 7 — GPS Augmentation: MATLAB & Python

Companion examples for **GPS Augmentation** (Lecture 7).

## Topics implemented
1. Standalone GPS positioning using simulated satellite pseudoranges.
2. Local-area DGPS: a known reference station estimates satellite-specific pseudorange corrections; a nearby rover applies them.
3. Wide-area differential concept: corrections are estimated at multiple reference stations and interpolated to the rover location.
4. A-GPS / TTFF: an illustrative acquisition-time model showing how almanac, ephemeris, time, approximate position and predicted Doppler can reduce acquisition search time.
5. SBAS vs GBAS architecture comparison (coverage and correction delivery are represented conceptually, not as certified signal implementations).

## Run
### Python
```bash
python -m pip install -r requirements.txt
python python/gps_augmentation.py
```
Open `python/GPS_Augmentation_L7.ipynb` in Jupyter and run all cells for the notebook version.

### MATLAB
Open `matlab/GPS_Augmentation_L7.m` and press **Run** (MATLAB R2016b or newer; script uses local functions).

## Important modeling assumptions
- All satellite positions and ranges are synthetic and expressed in a local Cartesian frame (metres).
- Pseudorange errors are generated synthetically. The model is designed to demonstrate the correction principle, not to process RINEX, broadcast ephemerides, RTCM, SBAS messages or smartphone GNSS measurements.
- The local DGPS example assumes the reference and rover observe the same satellites and that satellite-specific errors are sufficiently spatially correlated.
- The wide-area example uses inverse-distance weighting of station-derived corrections. This is a pedagogical interpolation model, not an operational SBAS algorithm.
- The TTFF curves are qualitative/illustrative and must not be interpreted as measured receiver performance.
- SBAS/GBAS labels indicate architecture: wide-area satellite broadcast versus local ground-based radio delivery.

## Expected outputs
The scripts print position errors and show figures for:
- standalone vs local-DGPS vs wide-area corrected position,
- reference-station correction field/interpolation,
- illustrative TTFF versus signal strength,
- SBAS/GBAS architecture summary.

## Repository alignment
The lecture points to the main repository:
https://github.com/atashgah/Navigation

Prepared for the educational material of Dr. Amiri Atashgah, University of Tehran.
