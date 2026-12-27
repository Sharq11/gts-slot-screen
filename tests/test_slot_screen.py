import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parents[1]))
from slot_screen import summed_excess, select, screened_search
from reproduce import results


class Tests(unittest.TestCase):
    def test_deficit_scores_zero(self):
        self.assertEqual(summed_excess([[1, 1]], [[5., 5.]])[0], 0)

    def test_finds_injected_window(self):
        b = np.full((100, 12), 25.); o = b.copy(); o[37] += 10
        best, value, n = screened_search(o, b, lambda i: float(o[i].sum()))
        self.assertEqual((best, n), (37, 10))

    def test_at_least_one(self):
        self.assertEqual(len(select(np.arange(3.), 0.01)), 1)

    def test_bad_input(self):
        with self.assertRaises(ValueError): summed_excess([[1]], [[0.]])
        with self.assertRaises(ValueError): select([1., 2.], 0)

    def test_published_numbers(self):
        self.assertEqual(results(0.10), {"simulated": (531, 544), "real": (19, 19), "real, dimmed": (83, 85)})


if __name__ == "__main__":
    unittest.main()
