# Model notes and equations

## 1. Constellation propagation

The demonstration starts with the lecture's nominal GPS baseline: 24 primary slots, six orbital planes, approximately 55° inclination, 20,200 km altitude, 26,560 km geocentric orbital radius and an orbital period close to 12 hours.

A circular two-body orbit is used for visual clarity. For a satellite in plane `p` and slot `s`:

\[
 n=\sqrt{\mu/r^3},\qquad u(t)=nt+u_{0,p,s}
\]

The orbit-plane coordinates are rotated by inclination and right ascension of the ascending node (RAAN). The satellite is propagated in ECI and transformed to ECEF using the Earth rotation angle. The six RAAN values are separated by 60 degrees; the four satellites in each plane are distributed in argument of latitude with a small illustrative inter-plane phase offset.

## 2. Receiver visibility

The receiver geodetic position is converted to ECEF. Satellite-receiver vectors are rotated into the local east-north-up frame. Azimuth and elevation are computed from the ENU vector, and satellites below 10 degrees elevation are excluded from the pseudorange solution.

## 3. C/A code and acquisition

The Python and MATLAB implementations generate GPS L1 C/A PRN 1 using the two 10-stage LFSRs and the PRN-specific G2 tap pair. The resulting sequence has 1,023 chips and repeats every 1 ms at 1.023 Mchip/s.

The simplified complex-baseband signal is

\[
 r[k]=A\,c[k-\tau]\,e^{j2\pi f_D t_k}+w[k],
\]

where `c` is the sampled C/A code, `\tau` is an imposed code delay, `f_D` is an imposed Doppler frequency and `w` is complex Gaussian noise. The acquisition search wipes candidate Doppler frequencies and evaluates circular FFT correlations over code phase.

Default teaching example: 4 samples/chip (4.092 MHz), 1 ms coherent interval, PRN 1, 1,750 Hz Doppler and 153.25-chip code phase. The search grid uses 250 Hz Doppler spacing; the code-phase spacing is one sample, or 0.25 chip.

## 4. Code pseudorange and atmospheric terms

For each visible satellite, the synthetic code pseudorange is assembled as

\[
 P_{L1}=\rho+b_r-b_s+T+I_{L1}+e_{orb}+e_{mp}+e_{code},
\]

where `rho` is geometric range, `b_r` is receiver clock bias in metres, `b_s` is the satellite-clock residual expressed in metres, `T` is a simplified tropospheric delay, `I_L1` is the first-order ionospheric delay, and the remaining terms represent orbit, multipath and code-measurement residuals.

The first-order ionospheric term scales approximately with inverse frequency squared:

\[
 I(f)=I_{L1}\left(\frac{f_{L1}}{f}\right)^2.
\]

A thin-shell mapping approximation is used for the elevation dependence. Tropospheric delay is represented by a simple elevation mapping. These are intentionally compact teaching models, not operational atmospheric correction algorithms.

## 5. Dual-frequency ionosphere-free observable

The first-order ionosphere-free code combination is

\[
 P_{IF}=\frac{f_{L1}^{2}P_{L1}-f_{L2}^{2}P_{L2}}
 {f_{L1}^{2}-f_{L2}^{2}}.
\]

It removes the first-order ionospheric term but increases measurement noise. The comparison in the results therefore reflects both effects rather than treating dual-frequency positioning as error-free.

## 6. PVT estimation

The receiver state is

\[
 \mathbf{x}=[X_r,Y_r,Z_r,b_r]^T,
\]

where `b_r` is receiver clock bias in metres. A nonlinear weighted least-squares iteration minimizes pseudorange residuals using the geometric ranges and a simple elevation-dependent weight. The displayed position error is the 3-D ECEF error relative to the known static test point. PDOP is computed from the visible-satellite line-of-sight geometry matrix.

The PVT example estimates position and receiver clock bias. It does not estimate receiver velocity; Doppler is introduced separately in the acquisition example to demonstrate the observable.
