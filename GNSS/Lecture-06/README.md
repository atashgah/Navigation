# GNSS Lecture 6 — GPS/GNSS Error Sources

MATLAB and Python/Jupyter teaching examples accompanying **L6-GNSS.pdf**. The simulations cover the error-source material in the lecture: satellite/receiver clock effects, orbit (ephemeris) error, ionospheric delay, tropospheric delay, multipath, receiver noise, UERE, and the influence of satellite geometry on positioning accuracy.

## Learning outcomes

After running the examples, students should be able to:

1. Convert a clock offset into its range-equivalent error using \(c\,\Delta t\).
2. Explain why the first-order ionospheric code delay varies as \(1/f^2\), and why its carrier-phase contribution has the opposite sign.
3. Demonstrate first-order ionosphere cancellation with a dual-frequency ionosphere-free code combination.
4. Compare the elevation dependence of ionospheric and tropospheric delays.
5. Explain why local multipath is receiver-environment dependent.
6. Combine independent residual range-error components using the UERE root-sum-square model.
7. Show that the same UERE can produce different position errors when satellite geometry changes.

## Repository structure

```text
GNSS_L6_Code/
├── README.md
├── YT_VIDEO_GUIDE.md
├── requirements.txt
├── GNSS_Lecture6_Error_Sources.ipynb
├── Python/
│   ├── gnss_error_simulation.py
│   └── test_gnss_error_simulation.py
├── MATLAB/
│   └── gnss_error_simulation.m
└── outputs/
    ├── 01_atmospheric_delays_vs_elevation.png
    ├── 02_ionosphere_frequency_and_sign.png
    ├── 03_local_multipath_example.png
    ├── 04_uere_error_budget.png
    └── 05_geometry_and_position_error.png
```

## Run the Python example

From the repository root:

```bash
python -m pip install -r requirements.txt
python Python/gnss_error_simulation.py
```

The script prints the key numerical results and writes the figures to `outputs/`. To run it from another Python file or an interactive console:

```python
from Python.gnss_error_simulation import run_simulation
results = run_simulation(seed=42, n_mc=3000)
print(results["sigma_uere_m"])
```

Open `GNSS_Lecture6_Error_Sources.ipynb` in Jupyter Notebook, JupyterLab, or VS Code to run the same material step by step. Run the numerical checks from the repository root with:

```bash
python -m unittest discover -s Python -p "test_*.py" -v
```

## Run the MATLAB example

Open MATLAB, set the Current Folder to the repository root, and run:

```matlab
addpath('MATLAB')
results = gnss_error_simulation();
```

The function uses base MATLAB functions and does not require the Mapping Toolbox or Navigation Toolbox. It saves the same five figures to `outputs/`. The plotting commands `xline` and `yline` require MATLAB R2018b or later.

## Main models and equations

**Clock range equivalent**

\[
\Delta \rho_{clk}=c\,\Delta t.
\]

A clock offset of 1 microsecond corresponds to approximately 299.8 m of range. The receiver clock bias is estimated together with the three position components in the least-squares positioning example.

**First-order ionospheric delay**

\[
I(f)=\frac{40.3\,TEC}{f^2},\qquad
I_{code}=+I(f),\qquad I_{carrier}=-I(f),
\]

where TEC is in electrons/m² and frequency is in Hz. In the code, TEC is entered in TECU, with 1 TECU = \(10^{16}\) electrons/m². A thin-shell mapping factor is used to illustrate the slant-delay dependence on elevation.

**Dual-frequency ionosphere-free code combination**

\[
P_{IF}=\frac{f_1^2P_1-f_2^2P_2}{f_1^2-f_2^2}.
\]

This removes the first-order dispersive ionospheric term under the model assumptions; measurement noise remains and is amplified by the combination. Because the troposphere is treated as non-dispersive at GNSS frequencies, the ionosphere-free combination does not remove the tropospheric delay.

**Tropospheric delay**

The example uses a simple secant mapping, \(m(e)=1/\sin(e)\), applied to illustrative zenith hydrostatic and wet delays. This is intentionally a classroom approximation, not a full Saastamoinen/Niell tropospheric model. The neutral-atmosphere delay is treated as essentially non-dispersive at GNSS frequencies.

**UERE**

\[
\sigma_{UERE}=\sqrt{\sigma_{eph}^2+\sigma_{clk}^2+\sigma_{ion}^2+
\sigma_{trop}^2+\sigma_{mp}^2+\sigma_{rcv}^2}.
\]

The six residual standard deviations in the code are illustrative values selected for teaching. They are not universal GNSS performance numbers. The Monte Carlo position solution uses independent, zero-mean range errors with this same UERE in two different satellite geometries.

## Scope and limitations

- All satellite geometry and range-error data are synthetic and deterministic for a fixed random seed; no RINEX files, broadcast ephemerides, live GNSS measurements, or smartphone logs are used.
- The first-order ionosphere model omits higher-order terms, temporal gradients, and detailed broadcast-model estimation.
- The troposphere model is deliberately simplified; use a validated tropospheric model for research-grade processing.
- Multipath traces are synthetic examples to demonstrate receiver-environment dependence, not measured channel data.
- The UERE values are illustrative post-correction residuals. The position solution is a linearized local ENU least-squares demonstration, not a complete standalone GNSS receiver.

## References to the lecture slides

The examples follow the order of the lecture: clock/orbit errors (page 4), ionospheric effects and dual-frequency dependence (pages 5–6), tropospheric delay (page 7), multipath and receiver noise (page 8), and UERE (page 9). Pages 10–12 identify MATLAB, Python, and the GitHub repository as the implementation resources.

**Course repository shown in the lecture:** https://github.com/atashgah/Navigation
