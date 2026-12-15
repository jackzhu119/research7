"""Data-free regression tests for the paper's two numerical operations."""
import unittest
import numpy as np

from direct import verify
from four_draw import count_auc, rank_auc
from integration import block, diagnostics
from surrogates import paired, fidelity, log_covariance


class SurrogateTests(unittest.TestCase):
    def setUp(self):
        self.x = np.random.default_rng(2057).standard_t(5, (7, 3, 500)).astype("f")
        self.x[2, :, 3:8] = 0
        self.keys = [f"test/{j}" for j in range(len(self.x))]

    def test_spectral_and_log_covariance_invariance(self):
        projected, plain = paired(self.x, self.keys, 0)
        for y in (projected, plain):
            xfft, yfft = [np.fft.rfft(a.astype(float)) for a in (self.x, y)]
            np.testing.assert_allclose(xfft[:, :, [0, -1]], yfft[:, :, [0, -1]], atol=1e-5)
            errors = fidelity(self.x, y)
            for k in ("spectral", "covariance", "log_cov_max"):
                self.assertLess(errors[k].max(), 2e-7)
            # A fixed linear logit suffices to check rank invariance on this fixture.
            w = np.arange(1, 7) / 10
            np.testing.assert_array_equal(np.argsort(log_covariance(self.x) @ w),
                                          np.argsort(log_covariance(y) @ w))
        self.assertLess(fidelity(self.x, projected)["marginal"].mean(),
                        fidelity(self.x, plain)["marginal"].mean())

    def test_keys_and_zero_frequency_fallback(self):
        z, _ = paired(self.x, self.keys, 12000)
        a, _ = paired(self.x[::-1], self.keys[::-1], 12000)
        np.testing.assert_array_equal(a[::-1], z)
        self.assertFalse(np.array_equal(z, paired(self.x, self.keys, 12001)[0]))
        zeros = np.zeros_like(self.x)
        np.testing.assert_array_equal(paired(zeros, self.keys, 0)[0], zeros)
        with self.assertRaises(ValueError):
            paired(self.x, ["one"] * len(self.x), 0)


class OrderTests(unittest.TestCase):
    def test_signs_and_ties(self):
        for r, effect in [([.9,.9,.9,.1], .25), ([.51,.51,.51,.05], -.75), ([.5]*4, 0)]:
            values = block([0,1], [.4,.6], [[.5]*4, r])
            self.assertEqual(values["order_effect"], effect)
            self.assertEqual(values["total"], values["residual"] + effect)
        for fn in (rank_auc, count_auc):
            self.assertEqual(fn([(0, .5), (1, .5), (0, .4)]), .75)
        with self.assertRaises(ValueError):
            block([1,1], [.2,.3], [[.2]*4, [.3]*4])

    def test_two_independent_calculations(self):
        rng = np.random.default_rng(13)
        for n in (5, 45, 80, 120):
            x, y = rng.random(n), np.arange(n) % 2
            for z in (rng.random((n,32)).round(1), np.tile(x[:,None], (1,32))):
                a, b = diagnostics(y,x,z), verify(y,x,z)
                self.assertEqual(a.keys(), b.keys())
                for k in a:
                    self.assertAlmostEqual(a[k], b[k], places=12)


if __name__ == "__main__":
    unittest.main()
