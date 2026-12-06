"""Lecture 3: Time Derivatives and Earth Model.
Run: python python/l3_earth_model_demo.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# WGS-84
A_WGS84 = 6378137.0
F_WGS84 = 1.0 / 298.257223563
E2_WGS84 = F_WGS84 * (2.0 - F_WGS84)
OMEGA_E = 7.292115e-5  # rad/s
GM_WGS84 = 3.986004418e14
GAMMA_E = 9.7803253359
K_SOMIGLIANA = 0.00193185265241


def skew(w):
    """3x3 skew matrix such that skew(w) @ v == cross(w, v)."""
    x, y, z = np.asarray(w, dtype=float).reshape(3)
    return np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


def rot_z(angle):
    """Right-handed active rotation about +z."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])


def dcm_derivative(C_A_B, omega_BA_A):
    """For C_A_B mapping B-components to A-components:
       Cdot = skew(omega_BA_A) @ C_A_B.
    """
    return skew(omega_BA_A) @ C_A_B


def transport_derivative(r, rdot_B, omega_BA_A):
    """Return (dr/dt)_A = (dr/dt)_B + omega_BA x r."""
    return np.asarray(r) * 0 + np.asarray(rdot_B) + np.cross(omega_BA_A, r)


def rotating_frame_acceleration(r, v_rel, a_rel, omega, alpha, a_origin=None):
    """Absolute acceleration resolved in A for a point in rotating frame B."""
    if a_origin is None:
        a_origin = np.zeros(3)
    return (np.asarray(a_origin) + np.asarray(a_rel)
            + 2*np.cross(omega, v_rel)
            + np.cross(alpha, r)
            + np.cross(omega, np.cross(omega, r)))


def radii_of_curvature(phi, a=A_WGS84, e2=E2_WGS84):
    """Prime-vertical N and meridian M radii [m]; phi in radians."""
    den = np.sqrt(1.0 - e2*np.sin(phi)**2)
    N = a / den
    M = a*(1.0-e2) / den**3
    return N, M


def geodetic_to_ecef(phi, lam, h, a=A_WGS84, e2=E2_WGS84):
    """Geodetic latitude/longitude [rad], ellipsoidal height [m] -> ECEF [m]."""
    N, _ = radii_of_curvature(phi, a, e2)
    x = (N+h)*np.cos(phi)*np.cos(lam)
    y = (N+h)*np.cos(phi)*np.sin(lam)
    z = (N*(1-e2)+h)*np.sin(phi)
    return np.array([x, y, z])


def ecef_to_geodetic(x, y, z, a=A_WGS84, f=F_WGS84, tol=1e-13, max_iter=15):
    """ECEF [m] -> geodetic phi, lambda [rad], ellipsoidal h [m].
    Iterative latitude update; robust for ordinary terrestrial points.
    """
    e2 = f*(2-f)
    p = np.hypot(x, y)
    lam = np.arctan2(y, x)
    if p < 1e-9:
        phi = np.sign(z)*np.pi/2
        b = a*(1-f)
        return phi, lam, abs(z)-b
    phi = np.arctan2(z, p*(1-e2))
    h = 0.0
    for _ in range(max_iter):
        N = a/np.sqrt(1-e2*np.sin(phi)**2)
        h_new = p/np.cos(phi)-N
        phi_new = np.arctan2(z, p*(1-e2*N/(N+h_new)))
        if abs(phi_new-phi) < tol and abs(h_new-h) < 1e-7:
            phi, h = phi_new, h_new
            break
        phi, h = phi_new, h_new
    N = a/np.sqrt(1-e2*np.sin(phi)**2)
    h = p/np.cos(phi)-N
    return phi, lam, h


def somigliana_gravity(phi, h=0.0):
    """Normal gravity [m/s^2], Somigliana on ellipsoid plus simple height correction.
    The first-order height correction is an approximation, not a full gravity field.
    """
    s2 = np.sin(phi)**2
    gamma0 = GAMMA_E*(1+K_SOMIGLIANA*s2)/np.sqrt(1-E2_WGS84*s2)
    # First-order free-air approximation for modest h.
    return gamma0*(1 - 2*h/A_WGS84 + 3*(h/A_WGS84)**2)


def check_round_trip():
    cases = [(0, 0, 0), (np.deg2rad(45), np.deg2rad(30), 1200),
             (np.deg2rad(-70), np.deg2rad(150), 25000),
             (np.deg2rad(89.0), np.deg2rad(-40), 100)]
    for phi, lam, h in cases:
        xyz = geodetic_to_ecef(phi, lam, h)
        p2, l2, h2 = ecef_to_geodetic(*xyz)
        assert abs(p2-phi) < 1e-9
        assert abs(np.arctan2(np.sin(l2-lam), np.cos(l2-lam))) < 1e-9
        assert abs(h2-h) < 1e-3
    print("PASS: WGS-84 geodetic/ECEF round-trip checks")


def animate_rotating_frame(save_path=None):
    """Animated rotating axes and a vector fixed in the rotating frame."""
    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(111, projection="3d")
    ax.set(xlim=(-1.4, 1.4), ylim=(-1.4, 1.4), zlim=(-0.5, 1.2),
           xlabel="x", ylabel="y", zlabel="z",
           title="Rotating frame: vector components and transport")
    ax.set_box_aspect((1, 1, 0.7))
    origin = np.zeros(3)
    vec_B = np.array([1.0, 0.55, 0.25])
    omega = 0.8  # rad/s
    duration = 2*np.pi/omega

    def draw(k):
        ax.cla()
        ax.set(xlim=(-1.4, 1.4), ylim=(-1.4, 1.4), zlim=(-0.5, 1.2),
               xlabel="x", ylabel="y", zlabel="z",
               title="Rotating frame: vector components and transport")
        ax.set_box_aspect((1, 1, 0.7))
        t = duration*k/100
        C = rot_z(omega*t)
        axes = C @ np.eye(3)
        for i, col in enumerate(["tab:red", "tab:green", "tab:blue"]):
            ax.quiver(*origin, *axes[:, i], color=col, length=1.0, normalize=True)
        r = C @ vec_B
        ax.quiver(0, 0, 0, *r, color="black", linewidth=2, arrow_length_ratio=.12)
        # omega direction is out of the page (+z)
        ax.quiver(0, 0, 0, 0, 0, .7, color="tab:purple", linewidth=2)
        ax.text(0, 0, .78, r"$\omega_{B/A}$", color="tab:purple")
        ax.text(0.05, -1.25, 1.0, f"t = {t:.2f} s")
    anim = FuncAnimation(fig, draw, frames=101, interval=45, blit=False)
    if save_path:
        anim.save(save_path, writer="pillow", fps=20)
    return anim


def animate_earth(save_path=None):
    """Animated geodetic point moving in longitude above WGS-84 ellipsoid."""
    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(111, projection="3d")
    u = np.linspace(0, 2*np.pi, 80)
    v = np.linspace(-np.pi/2, np.pi/2, 40)
    U, V = np.meshgrid(u, v)
    b = A_WGS84*(1-F_WGS84)
    X = A_WGS84*np.cos(V)*np.cos(U)/1e6
    Y = A_WGS84*np.cos(V)*np.sin(U)/1e6
    Z = b*np.sin(V)/1e6
    ax.plot_surface(X, Y, Z, alpha=.25, linewidth=0)
    ax.set_box_aspect((1, 1, b/A_WGS84))
    ax.set(xlabel="ECEF x (10^6 m)", ylabel="ECEF y (10^6 m)",
           zlabel="ECEF z (10^6 m)", title="WGS-84 ellipsoid and geodetic surface point")
    phi, h = np.deg2rad(35), 1500.0
    point, = ax.plot([], [], [], "ro", markersize=7)
    normal, = ax.plot([], [], [], "r-", linewidth=2)
    def update(k):
        lam = 2*np.pi*k/100
        xyz = geodetic_to_ecef(phi, lam, h)
        xyz_m = xyz/1e6
        n = np.array([np.cos(phi)*np.cos(lam), np.cos(phi)*np.sin(lam), np.sin(phi)])
        point.set_data([xyz_m[0]], [xyz_m[1]])
        point.set_3d_properties([xyz_m[2]])
        q = xyz_m + .55*n
        normal.set_data([xyz_m[0], q[0]], [xyz_m[1], q[1]])
        normal.set_3d_properties([xyz_m[2], q[2]])
        return point, normal
    anim = FuncAnimation(fig, update, frames=101, interval=55, blit=False)
    if save_path:
        anim.save(save_path, writer="pillow", fps=18)
    return anim


if __name__ == "__main__":
    check_round_trip()
    phi = np.deg2rad(45)
    N, M = radii_of_curvature(phi)
    print(f"At 45 deg: N={N:.3f} m, M={M:.3f} m")
    print(f"Somigliana gravity at 45 deg: {somigliana_gravity(phi):.8f} m/s^2")
    # Uncomment to save animations as GIF:
    # animate_rotating_frame("figures/rotating_frame.gif")
    # animate_earth("figures/wgs84_point.gif")
    animate_rotating_frame()
    animate_earth()
    plt.show()
