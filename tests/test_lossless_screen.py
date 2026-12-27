import math, sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parents[1]))
from lossless_screen import survivors, lossless_search

GAMMA, PRE = 2.5, 5.0


def first_pass(f, b, vb, resp, n_norm):
    """GTS first pass written out directly, one template at a time."""
    b = np.maximum(0, b); d = f - b; vn = b + vb; w = 1 / (np.maximum(b, f) + vb); out = []
    for r in resp:
        s = (r * d * w).sum() / (r * r * w).sum(); sq = math.sqrt((r * r * w).sum())
        ll = (0.5 * (np.log(vn * w) + d ** 2 / vn - (f - b - r * s) ** 2 * w)).sum()
        if s > 1e-6:
            logp = math.log(1 - math.exp(-s * sq / GAMMA)) - math.log(s)
        else:
            logp = -math.log(GAMMA) + math.log(sq)
        o = 1 + math.erf(s * sq / math.sqrt(2))
        out.append(-math.log(sq) + (math.log(o) if o > 0 else -math.inf) + logp + ll + math.log(GAMMA))
    m = max(out)
    return m + math.log(sum(math.exp(x - m) for x in out)) - math.log(n_norm)


def make(seed, level, scale=1.0, n=150):
    g = np.random.default_rng(seed); R = g.gamma(0.7, 1.0, (60, 40))
    b = level * g.uniform(0.5, 2, (n, 40)); v = b * g.uniform(0, 0.2, (n, 40))
    t = R[g.integers(60, size=n)]; amp = g.uniform(0, 8, n) / np.sqrt((t * t / b).sum(1))
    return g.poisson(b + t * amp[:, None]).astype(float), b, v, R * scale


class Tests(unittest.TestCase):
    def check(self, f, b, v, R):
        want = [i for i in range(len(f)) if first_pass(f[i], b[i], v[i], R, 90) >= PRE]
        got = survivors(f, b, v, R, 90)
        self.assertEqual(got.tolist(), want)
        return len(want)

    def test_same_windows_as_direct_first_pass(self):
        for seed, level in enumerate((0.05, 1, 10, 1000)):
            n = self.check(*make(seed, level))
            self.assertTrue(0 < n < 150)

    def test_extreme_response_units(self):
        for scale in (1e8, 1e-8):
            self.check(*make(7, 5, scale))

    def test_empty_and_negative_background(self):
        f, b, v, R = make(3, 5)
        # nearly empty windows may be kept as a precaution, but none may be lost
        want = {i for i in range(len(f)) if first_pass(f[i] * 0, b[i], v[i], R, 90) >= PRE}
        self.assertLessEqual(want, set(survivors(f * 0, b, v, R, 90).tolist()))
        b[:, ::7] = -1
        self.check(f, b, v + 0.1, R)

    def test_undefined_window_is_kept(self):
        f, b, v, R = make(4, 5); f[11, 3] = np.nan
        self.assertIn(11, survivors(f, b, v, R, 90))

    def test_deep_deficit_is_kept_like_gts(self):
        f, b, v, R = make(8, 1000)
        f[20] = 0  # nearly empty window: GTS's own value is NaN and it continues
        self.assertIn(20, survivors(f, b, v, R, 90))
        best, value, n = lossless_search(f[20:21], b[20:21], v[20:21], R, 90, lambda i: float("nan"))
        self.assertEqual((best, value, n), (None, None, 1))

    def test_search_matches_full(self):
        f, b, v, R = make(5, 5); full = [first_pass(f[i], b[i], v[i], R, 90) for i in range(len(f))]
        best, value, n = lossless_search(f, b, v, R, 90, lambda i: full[i])
        self.assertEqual((best, value), (int(np.argmax(full)), max(full)))
        self.assertLess(n, len(f))

    def test_quiet_data(self):
        f, b, v, R = make(6, 5)
        self.assertEqual(lossless_search(b, b, v, R, 90, lambda i: 0.0), (None, None, 0))


if __name__ == "__main__":
    unittest.main()
