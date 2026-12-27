"""Recompute the headline numbers from the stored per-window scores."""
from pathlib import Path
import numpy as np
from slot_screen import select

DATA = Path(__file__).parent / "data"
THRESHOLD = 7.90          # 5 of 105 held-out background windows exceed it
GTS, SUM = 0, 1           # rows of each score block


def counts(blocks, fraction=0.10, threshold=THRESHOLD):
    full = kept = 0
    for x in blocks:
        if x[GTS].max() > threshold:
            full += 1
            kept += x[GTS][select(x[SUM], fraction)].max() > threshold
    return int(kept), full


def results(fraction=0.10):
    sim = np.load(DATA / "simulated_scores.npz")["scores"]
    # exact threshold: midway between 5th and 6th highest background score
    bg = np.sort(sim[:, 0, GTS].max(-1))[::-1]
    exact = float((bg[4] + bg[5]) / 2)
    return {
        "simulated": counts(sim[:, 1:].reshape(-1, *sim.shape[2:]), fraction, exact),
        "real": counts(np.load(DATA / "real_scores.npz")["scores"], fraction),
        "real, dimmed": counts(np.load(DATA / "dimmed_scores.npz")["scores"], fraction),
    }


if __name__ == "__main__":
    for f in (0.05, 0.10, 0.13):
        for name, (k, n) in results(f).items():
            print(f"{f:.0%} of windows | {name:13s} | kept {k}/{n} = {k/n:.1%}")
