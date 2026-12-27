"""Lossless screen for the Gamma-ray Targeted Search (GTS) likelihood.

GTS scores each window in two passes and skips the slow second pass when the first-pass
value is below a pre-threshold (default 5). This module evaluates that same first pass for
all windows at once, with two matrix products, and returns the windows that need the
second pass. See LOSSLESS.md for the derivation and limits.
"""
import numpy as np
from scipy.special import erf


def survivors(counts, background, variance, response, n_norm, gamma=2.5, prethresh=5.0, margin=1e-6):
    """Indices of the windows GTS would send to its second pass.

    counts, background, variance: arrays (windows, channels).
    response: array (templates, channels), templates = spectra x visible sky points.
    n_norm: spectra x all sky points, the number GTS normalises by.
    gamma, prethresh: must match the settings of the Likelihood object used afterwards.
    Windows whose GTS first-pass value is undefined (NaN) are kept, as GTS does.
    """
    f = np.asarray(counts, float).T
    b = np.maximum(0, np.asarray(background, float)).T
    vb = np.asarray(variance, float).T
    r = np.asarray(response, float)
    if not (f.ndim == r.ndim == 2 and f.shape == b.shape == vb.shape and r.shape[1] == f.shape[0]):
        raise ValueError("need (windows, channels) arrays and a (templates, channels) response")
    d, vn = f - b, b + vb
    with np.errstate(all="ignore"):
        w = 1 / (np.maximum(b, f) + vb)
        k = 0.5 * (np.log(vn * w) + d * d / vn - d * d * w).sum(0)
        # rounding allowance: grows with the size of the terms being subtracted
        tol = margin + 1e-12 * (np.abs(np.log(vn * w)) + d * d / vn + d * d * w).sum(0)
        si = np.sqrt((r * r) @ w)
        z = (r @ (d * w)) / si
        # upper bound on the first-pass value: cheap, removes most windows
        zmax = z.max(0)
        bound = k + np.maximum(zmax, 0) ** 2 / 2 + np.log(2) + np.log(len(r) / n_norm)
        # below z = -8, 1 + erf underflows to 0 in GTS and its value becomes NaN: keep
        deep = zmax < -8
        live = np.flatnonzero(~(bound < prethresh - tol) | deep)
        # exact first-pass value for the rest
        x = z[:, live]
        s = x / si[:, live]
        prior = np.where(s > 1e-6, np.log(-np.expm1(-x / gamma) * gamma / x), 0.0)
        # GTS evaluates 1 - exp(-x/gamma) directly, which can round up to a factor 2 for tiny x
        prior = np.where((s > 1e-6) & (x < 1e-8), np.log(2), prior)
        q = x * x / 2 + np.log(1 + erf(x / np.sqrt(2))) + prior
        m = q.max(0)
        value = k[live] + m + np.log(np.exp(q - m).sum(0)) - np.log(n_norm)
    return live[~(value < prethresh - tol[live]) | deep[live]]


def lossless_search(counts, background, variance, response, n_norm, likelihood, **settings):
    """Run likelihood(window_index) only where GTS would do its second pass.

    Returns (best_window, best_value, windows_evaluated). The first two are None if no window
    reaches the pre-threshold or gives a defined score. Undefined (NaN) scores never count as
    detections. For any detection threshold at or above the pre-threshold, detections,
    scores and best windows equal those of the full search.
    """
    keep = survivors(counts, background, variance, response, n_norm, **settings)
    if not len(keep):
        return None, None, 0
    values = np.array([likelihood(int(i)) for i in keep], float)
    if np.any(np.isposinf(values)):
        raise ValueError("likelihood returned an infinite value")
    if np.all(np.isnan(values)):
        return None, None, len(keep)
    j = int(np.nanargmax(values))
    return int(keep[j]), float(values[j]), len(keep)
