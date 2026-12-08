# Lecture 2 — Reference Frames & Transformations

**Global Positioning: Concepts to Smartphone Applications**  
Dr. Amiri Atashgah — University of Tehran

Companion code for the lecture presentation `L2-GNSS.pptx`. The examples cover the reference-frame and coordinate-transformation topics presented in the slides: ECI/ECEF, local-level ENU/NED, wander frame, body/local-level attitude, elementary rotations, rotation composition, small-angle approximation, and DCM checks.

## Files

| File | Purpose |
|---|---|
| `L2_Reference_Frames_Transformations.ipynb` | Step-by-step Python/Jupyter notebook for demonstrations during the YouTube lecture |
| `reference_frames.py` | Reusable Python functions for DCMs and frame transformations |
| `L2_Reference_Frames_Transformations.m` | MATLAB script containing equivalent examples and local helper functions |
| `requirements.txt` | Python dependency list |

## Python / Jupyter

1. Install Python 3.9+ and Jupyter.
2. Install the dependency:

   ```bash
   python -m pip install -r requirements.txt
   ```

3. Open `L2_Reference_Frames_Transformations.ipynb` in Jupyter Notebook, JupyterLab, or Google Colab. Keep `reference_frames.py` in the same folder as the notebook.
4. To run the standalone demonstration:

   ```bash
   python reference_frames.py
   ```

## MATLAB

Open `L2_Reference_Frames_Transformations.m` in MATLAB and run the script. It uses local functions at the end of the script, supported by MATLAB R2016b and newer.

## Coordinate and rotation conventions

The code uses the notation

\[
\mathbf r^{DEST}=C_{DEST,SRC}\,\mathbf r^{SRC}.
\]

Thus, the subscripts identify the destination frame first and the source frame second. Angles are in **radians**. The DCM inverse is its transpose for a proper orthogonal rotation matrix.

- **ECI → ECEF:** simplified constant-rate Earth rotation about the common z-axis.
- **ECEF ↔ ENU:** geodetic latitude and longitude; Up is the reference-ellipsoid normal.
- **ENU ↔ NED:** explicit axis reordering and Down/Up sign change.
- **ENU ↔ wander:** the wander x-axis is rotated counter-clockwise from East toward North by positive `alpha`; ECEF ↔ wander is formed by chaining the ECEF/ENU and ENU/wander DCMs.
- **Body ↔ local-level:** the implementation follows the explicit body-to-local matrix printed on slide 19: `C_ENU_BODY = Rz(yaw) @ Rx(pitch) @ Ry(roll)`. The rightmost matrix acts first on a column vector.
- **Small rotations:** slide 14 is implemented using its three-angle sequence and first-order approximation, rather than a generic rotation-vector convention.

**Important:** rotation signs, angle definitions, and Euler sequences vary between navigation texts and applications. The presentation emphasizes that the convention must be declared and kept consistent. The convention above is stated explicitly so the sample code is reproducible; adapt it when matching a different textbook equation or vehicle-axis definition. The slide text describes the orbital frame conceptually but does not provide enough numerical orbital geometry to define a unique orbital-frame example, so the code does not invent one. The final summary slide also mentions least-squares normal equations and error-state linearization, but these topics are not developed in the supplied lecture slides and are therefore not included in this companion code.

## Suggested YouTube demonstration flow

1. Show `C_DEST_SRC` notation and why transformation indices must match.
2. Rotate a simple vector from ECI to ECEF.
3. Convert a vector between ECEF and local ENU; verify the round trip.
4. Compare ENU and NED conventions.
5. Introduce the wander-frame angle.
6. Build a body-to-local DCM from three elementary rotations and show why order matters.
7. Chain body → ENU → ECEF → ECI.
8. Check orthogonality, determinant, and the transpose inverse.
9. Finish with the first-order small-angle approximation.

## Repository

GitHub repository: <https://github.com/atashgah/Navigation>

You can place these files in a folder such as `Lecture-02-Reference-Frames/` in the repository.

## Additional animated demonstrations and graph tests

The extra `Animation_Graph_Tests/` folder contains a second Jupyter notebook, a standalone Python generator, a MATLAB animation/graph script, pytest checks, and ready-made PNG/GIF outputs. These are additional teaching examples and do not replace the original lecture implementation.

See `Animation_Graph_Tests/README.md` for execution instructions. The Python script creates animations for ECI/ECEF rotation and body attitude relative to ENU, plus graphs for rotation-matrix elements, small-angle approximation error, DCM quality, ECEF/ENU geometry, and vector components in ECEF.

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
