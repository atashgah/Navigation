"""Lightweight numerical checks for the GNSS Lecture 6 example."""
import unittest
import numpy as np

from gnss_error_simulation import (
    GPS_L1_HZ,
    GPS_L2_HZ,
    C_LIGHT,
    dop_values,
    ionospheric_delay_m,
    ionosphere_free_code,
    local_geometry,
)


class TestGNSSErrorSimulation(unittest.TestCase):
    def test_clock_offset_range_equivalent(self):
        self.assertAlmostEqual(C_LIGHT * 1e-6, 299.792458, places=6)

    def test_ionosphere_inverse_square_frequency_law(self):
        i1 = ionospheric_delay_m(10.0, GPS_L1_HZ)
        i2 = ionospheric_delay_m(10.0, GPS_L2_HZ)
        self.assertAlmostEqual(float(i2 / i1), (GPS_L1_HZ / GPS_L2_HZ) ** 2, places=12)

    def test_dual_frequency_combination_cancels_first_order_ionosphere(self):
        true_range = 20_200_000.0
        tec = 10.0
        p1 = true_range + ionospheric_delay_m(tec, GPS_L1_HZ)
        p2 = true_range + ionospheric_delay_m(tec, GPS_L2_HZ)
        p_if = ionosphere_free_code(p1, p2)
        self.assertAlmostEqual(float(p_if - true_range), 0.0, places=6)

    def test_clustered_geometry_has_larger_pdop(self):
        H_open = local_geometry(
            np.arange(0.0, 360.0, 45.0),
            np.array([25, 35, 50, 40, 65, 55, 30, 45], dtype=float),
        )
        H_poor = local_geometry(
            np.array([0, 15, 30, 45, 60, 75, 90, 105], dtype=float),
            np.array([15, 20, 25, 18, 28, 22, 17, 26], dtype=float),
        )
        self.assertGreater(dop_values(H_poor)["PDOP"], dop_values(H_open)["PDOP"])


if __name__ == "__main__":
    unittest.main()
