# Time Derivatives and Earth Model — MATLAB & Python Labs

Companion code for Lecture 3: **Time Derivatives and Earth Model**.

The package follows the lecture topics:
1. Time derivative of a direction cosine matrix (DCM)
2. Transport theorem
3. Velocity/acceleration derivatives in a rotating frame
4. Terrain, geoid, and reference ellipsoid (conceptual distinction)
5. WGS-84 ellipsoid and radii of curvature
6. Geodetic ↔ ECEF coordinate transformations
7. Somigliana normal-gravity model
8. Implementation checks and common errors

## Quick start

### Python / Jupyter
```bash
python -m venv .venv
# Windows PowerShell:
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
jupyter lab
```
Open `notebooks/L3_Time_Derivatives_Earth_Model.ipynb` and run all cells.

Or run the standalone demo:
```bash
python python/l3_earth_model_demo.py
```

### MATLAB
Add the `matlab` folder to the MATLAB path, then run:
```matlab
L3_main
```
The main script runs numerical checks and opens animated rotating-frame and Earth-coordinate visualizations.

## Conventions (read before modifying)

- Earth-fixed Cartesian coordinates use ECEF: x toward the equator/Greenwich intersection, y toward 90° east, z toward the North Pole.
- Geodetic latitude `phi` is measured from the equatorial plane to the ellipsoid normal; longitude `lambda` is positive east.
- Heights are ellipsoidal heights `h` unless explicitly stated otherwise.
- WGS-84 constants are used consistently: `a = 6378137 m`, `f = 1/298.257223563`.
- DCM convention in these examples: `C_A_B` maps vector components from frame B into frame A.
- In the rotating-frame demo, `omega_BA_A` is the angular velocity of B relative to A, resolved in A. Therefore:
  `d(C_A_B)/dt = skew(omega_BA_A) * C_A_B`.
- Transport theorem:
  `(dr/dt)_A = (dr/dt)_B + omega_BA × r`.
- Acceleration decomposition for a point described relative to a rotating frame:
  `a_A = a_O + a_rel + 2 omega × v_rel + alpha × r + omega × (omega × r)`.

These are explicit convention choices for the code. If a different DCM direction or angular-velocity definition is used in a course derivation, transpose/sign changes may be required.

## Files

- `python/l3_earth_model_demo.py` — reusable functions, tests, and animation
- `notebooks/L3_Time_Derivatives_Earth_Model.ipynb` — narrated, executable Jupyter lesson
- `matlab/L3_main.m` — MATLAB entry point and animated examples
- `matlab/l3_earth_model.m` — WGS-84 and rotating-frame functions
- `requirements.txt` — Python dependencies

## Animated examples

The Python notebook creates:
- a rotating coordinate frame with a moving vector and angular-velocity direction;
- a 3D WGS-84 ellipsoid with a geodetic point and its local normal.

The MATLAB main script creates equivalent animated plots.

## Validation included

- Geodetic → ECEF → geodetic round-trip checks at multiple latitudes, longitudes, and heights.
- Orthogonality and determinant checks for DCMs.
- Numerical finite-difference check of the DCM derivative.
- Numerical verification of the transport-theorem relation.

📖 References
1.	Noureldin, A., Karamat, T. B., & Georgy, J. (2013). Fundamentals of Inertial Navigation, Satellite-based Positioning and their Integration. Springer.
2.	Kaplan, E. D., & Hegarty, C. J. (2006). Understanding GPS/GNSS: Principles and Applications. Artech House.

👨‍🏫 Instructor
Dr. M. A. Amiri Atashgah
Research and Educational Interests:
•	Navigation and Localization
•	GNSS / GPS and INS
•	Sensor Fusion
•	Aerospace Systems
•	Robotics and Autonomous Systems
•	Control and Path Planning
•	Machine Learning and Artificial Intelligence

📌 License
These materials are provided for educational and research purposes. Please acknowledge the original author when using or redistributing the materials.

________________________________________
⭐ If you find these materials useful, please Star this repository and subscribe to the YouTube channel.
Learn • Simulate • Implement • Innovate


