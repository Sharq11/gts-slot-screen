"""Rank search windows with a plain summed-count score, so an expensive
likelihood search only has to run on the most promising few."""
import numpy as np
from scipy.special import xlogy


def summed_excess(observed, background):
    """One-sided Poisson deviance of counts summed over detectors.

    observed, background: arrays (windows, detectors), same energy band
    (50-300 keV NaI in the benchmark). Returns one score per window.
    """
    n = np.asarray(observed, float).sum(axis=1)
    b = np.asarray(background, float).sum(axis=1)
    if n.shape != b.shape or not np.all(np.isfinite(n) & np.isfinite(b)) or np.any(n < 0) or np.any(b <= 0):
        raise ValueError("need finite counts >= 0 and background > 0, with matching shapes")
    return np.where(n > b, 2 * np.maximum(xlogy(n, n / b) - n + b, 0), 0)


def select(scores, fraction=0.10):
    """Indices of the best windows, best first. Always returns at least one."""
    scores = np.asarray(scores)
    if not 0 < fraction <= 1 or scores.ndim != 1 or not len(scores):
        raise ValueError("need a 1-D score array and 0 < fraction <= 1")
    return np.argsort(-scores, kind="stable")[: max(1, round(len(scores) * fraction))]


def screened_search(observed, background, likelihood, fraction=0.10):
    """Run likelihood(window_index) only on selected windows.

    Returns (best_window, best_value, windows_evaluated).
    """
    chosen = select(summed_excess(observed, background), fraction)
    values = np.array([likelihood(int(i)) for i in chosen])
    if not np.all(np.isfinite(values)):
        raise ValueError("likelihood returned a non-finite value")
    j = int(values.argmax())
    return int(chosen[j]), float(values[j]), len(chosen)
