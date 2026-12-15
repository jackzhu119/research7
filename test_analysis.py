"""Data-free regression tests for the perturbation and scoring procedures."""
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


class DecisionTests(unittest.TestCase):
    def test_equal_accuracy_and_auc_can_mask_changes(self):
        # One correction and one new error. All four pairs reverse.
        from decisions import paired_changes
        a = paired_changes([0, 0, 1, 1], [.1, .9, .2, .8], [.9, .1, .2, .8])
        self.assertEqual(a['net'], 0)
        self.assertEqual(a['change'], .5)
        self.assertEqual(a['net_auc'], 0)
        self.assertEqual(a['gross'], 1)
        self.assertEqual(a['loss'], .5)

    def test_cancelled_rates_are_ties(self):
        from decisions import count_rate
        # Residue from averaging differences when the counts are 7 vs 7.
        self.assertEqual(count_rate(1.7347234759768072e-19, 1800), 0)
        self.assertEqual(count_rate(7/1800, 1800), 7/1800)
        with self.assertRaises(ValueError):
            count_rate(.125, 10)

    def test_threshold_and_pair_ties(self):
        from decisions import paired_changes
        a = paired_changes([0, 1], [.4, .6], [.5, .5])
        self.assertEqual((a['worse'], a['better']), (.5, 0.))
        self.assertEqual((a['gross'], a['strict']), (.5, 0.))
        self.assertAlmostEqual(a['distance'], .1)
        unchanged = paired_changes([0, 1], [.4, .6], [[.4, .4], [.6, .6]])
        self.assertEqual(unchanged['change'] + unchanged['gross'], 0.)
        for z in ([[0., np.nan], [.5, .6]], [0., 1.1], [.1]):
            with self.assertRaises(ValueError):
                paired_changes([0, 1], [.4, .6], z)

    def test_review_uses_only_the_intact_margin(self):
        from decisions import review_order, review_block
        # The first trial has mean score .5 but large margins for both fits.
        p = np.array([[.1, .49, .7, .3], [.9, .51, .8, .2]])
        z = np.repeat(p[:, :, None], 2, axis=2)
        z[:, 1, :] = 1 - z[:, 1, :]
        self.assertEqual(review_order(p)[0], 1)
        row = review_block(p, z)
        np.testing.assert_allclose(row[:4], [.25, .25, .25, .0625])
        self.assertEqual(row[4+25], row[-1])
        np.testing.assert_array_equal(review_order([[.5, .5, .2]]), [0, 1, 2])
        with self.assertRaises(ValueError):
            review_block(p, z[:, :2, :])


if __name__ == "__main__":
    unittest.main()
