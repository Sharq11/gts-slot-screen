# GTS Slot Screen

Runs the slow part of a gamma-ray burst search on about 10% of the time windows instead of all of them.

Two modes:

| Mode | File | Detections kept (simulated) | Scoring speed-up, simplified benchmark | Scoring speed-up, full GTS program |
|---|---|---|---|---|
| Fast | `slot_screen.py` | 531 of 544 (97.6%) | about 7x | not tested |
| Lossless | `lossless_screen.py` | 544 of 544, identical scores | about 3x | about 2x |

In the full public GTS program at its default settings, the lossless mode makes the search loop about 1.5x faster and the whole program, plots included, about 1.2x faster, with identical saved results. Shorter searches gain less, down to almost nothing.

The lossless mode computes GTS's own pre-filter for all windows at once. Derivation, tests and limits are in [LOSSLESS.md](LOSSLESS.md). The rest of this page describes the fast mode.

The Gamma-ray Targeted Search (GTS) scores every time window against a grid of sky positions and spectra. This tool first ranks the windows with a plain count: add up the 50-300 keV photons in all 12 NaI detectors and compare with the background. Only the best-ranked windows go on to the full likelihood.

## Results

Best 10% of 447 windows (five lengths, 0.128-2.048 s), same detection threshold with and without screening:

| Test | Found by full search | Kept with screening |
|---|---|---|
| Simulated bursts on real Fermi-GBM background | 544 | 531 (97.6%) |
| Real bursts: the 20 faintest short GBM triggers since 2013 | 19 | 19 |
| The same real bursts dimmed to 50%, 30% and 20% | 85 | 83 (97.6%) |

Estimated saving in likelihood computing time: about 7x on background windows.

The burst selection rule and the pass mark (95% kept) were fixed before scoring. The dimmed test was added afterwards and is exploratory.

## Limits

- 19 of 19 is a small sample. It is consistent with a true retention rate as low as about 85%.
- The real bursts all triggered the satellite on board, so they are not truly sub-threshold.
- The speed figure is estimated from timed single windows. It covers the likelihood step only, not data loading, background fitting or detector responses.
- The benchmark used the unmodified GTS formula in a simplified setup: local sideband background, a +/-5.12 s search span and three spectra. It is not the operational NASA pipeline.
- The threshold comes from 105 background windows and is not a mission false-alarm rate.
- Ranking by summed counts is a standard idea. No claim of novelty is made.

## Use

```python
from slot_screen import screened_search
best, value, n = screened_search(observed, background, likelihood, fraction=0.10)
```

`observed` and `background` are (windows, detectors) arrays. `likelihood(i)` returns your full score for window `i`.

```python
from lossless_screen import lossless_search
best, value, n = lossless_search(counts, background, variance, response, n_norm, likelihood)
```

Here the arrays are (windows, channels), `response` is (templates, channels) and `n_norm` is spectra x sky points.

```sh
pip install -r requirements.txt
python reproduce.py
python -m unittest discover -s tests -v
```

## Credits

Data: NASA Fermi GBM, via HEASARC. Reference search: [USRA-STI Gamma-ray Targeted Search](https://github.com/USRA-STI/gamma-ray-targeted-search), Apache-2.0. This project is independent and not endorsed by NASA or USRA.

Author: Sharique Raza. License: Apache-2.0.
