"""Raw-count adapter tests, including a small Minuit baseline fit. No kernel needed."""

import unittest

import numpy as np

import run as adapter
from baseline import baseline_mask, baseline_prefit, deviance


class RawInputMath(unittest.TestCase):
    def test_native_overlap_preserves_constant(self):
        for edges in [
            np.linspace(-0.2, 0.2, 52),
            np.linspace(-0.2, 0.2, 21),
            np.linspace(-0.2, 0.2, 31),
            np.array([-0.2, -0.07, 0, 0.013, 0.2]),
        ]:
            w = adapter.overlap(edges)
            np.testing.assert_allclose(w @ np.ones(200), 1, atol=1e-12)
            np.testing.assert_allclose(np.diff(edges) @ w, np.full(200, 0.002), atol=1e-12)

    def test_me_normalization(self):
        w = adapter.overlap(np.linspace(-0.2, 0.2, 52))
        population = np.arange(1, 52, dtype=float)
        population /= population.sum()
        fine = population @ w
        self.assertAlmostEqual(float(fine.sum()), 1)
        self.assertAlmostEqual(float(fine @ np.full(200, 0.07)), 0.07)

    def test_poisson_zero_terms(self):
        self.assertAlmostEqual(
            deviance(np.array([2.0, 0, 4]), np.array([1.0, 0, 2]), np.full(3, 2.0)), 0
        )
        self.assertTrue(np.isfinite(deviance(np.array([0.0, 2]), np.array([4.0, 0]), np.ones(2))))
        self.assertEqual(deviance(np.array([1.0]), np.array([2.0]), np.array([-1.0])), 1e30)

    def test_baseline_selection(self):
        q = np.array([[0, 0, 0.079], [0, -0.08, 0], [0.2, 0, 0], [0.21, 0, 0], [0, 0.12, 0]])
        counts = np.array([4, 3, 2, 1, 0])
        np.testing.assert_array_equal(
            baseline_mask(q, counts, counts), [False, True, True, False, False]
        )

    def test_fresh_baseline(self):
        # Same grid, two different depletion bands. No stored fit inputs.
        centers = np.linspace(-0.19, 0.19, 20)
        q = np.stack(np.meshgrid(centers, centers, centers, indexing="ij"), axis=-1).reshape(-1, 3)
        x, y, z = q.T
        mixed = np.full(len(q), 200000.0)
        for slope in [-0.12, 0.18]:
            band = np.exp(-0.5 * (((y - slope * x) / 0.035) ** 2 + (z / 0.024) ** 2))
            expected = (1 + 0.4 * x * x) * (1 - (0.02 - 0.01 * (x / 0.2) ** 2) * band)
            same = np.rint(0.5 * mixed * expected)
            result, report = baseline_prefit(q, same, mixed, 0.5)
            self.assertEqual(report["migrad_status"], 0)
            self.assertAlmostEqual(
                report["parameters"][report["names"].index("slope")], slope, delta=0.003
            )
            np.testing.assert_allclose(result, expected, rtol=0, atol=1e-4)

    def test_invalid_edges_rejected(self):
        for edges in [[-0.2, 0, 0, 0.2], [-0.2, np.nan, 0.2], [-0.2, 0.1, 0.05, 0.2]]:
            with self.assertRaises(ValueError):
                adapter.overlap(np.array(edges))

    def test_outside_grid_rejected(self):
        with self.assertRaises(ValueError):
            adapter.overlap(np.linspace(-0.3, 0.3, 52))


if __name__ == "__main__":
    unittest.main()
