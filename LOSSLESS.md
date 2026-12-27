# Lossless mode: how it works

GTS already has a quick first pass. A window whose first-pass value is below the pre-threshold (5) never gets the slow numerical fit. That pre-filter is the GTS team's own work ([arXiv:1612.02395](https://arxiv.org/abs/1612.02395), section 5.3). This mode computes the same first pass for all windows at once, so only the windows that need the slow fit go through GTS.

## Derivation

For one window and channel j: counts f, background b >= 0, background variance v, excess d = f - b. For template i with response r_ij, the first pass uses

    w_j = 1 / (max(b_j, f_j) + v_j)          the same for every template
    s_i = sum_j r_ij d_j w_j / sum_j r_ij^2 w_j

Put a_i = sqrt(sum_j r_ij^2 w_j) and z_i = s_i a_i. Since s_i minimises sum_j (d_j - r_ij s)^2 w_j, that sum equals sum_j d_j^2 w_j - z_i^2. The GTS value for template i is then

    L_i = K + z_i^2/2 + h_i
    K   = 1/2 sum_j [ log((b_j + v_j) w_j) + d_j^2/(b_j + v_j) - d_j^2 w_j ]
    h_i = log(1 + erf(z_i/sqrt2)) + log( gamma (1 - exp(-z_i/gamma)) / z_i )

The second term of h_i is replaced by 0 when s_i <= 1e-6, as in GTS. The window's value is log( sum_i exp(L_i) / N ), where N is spectra x sky points.

**Two matrix products.** z_i for all windows needs only R(d w) and R^2 w.

**Bound.** 1 + erf <= 2, and gamma (1 - exp(-z/gamma)) / z <= 1 for z > 0, so h_i <= log 2 always. For z_i <= 0, z_i^2/2 + h_i <= log 2 as well, because 1 + erf(z/sqrt2) <= exp(-z^2/2) there. With n visible templates,

    value <= K + max(0, max_i z_i)^2 / 2 + log 2 + log(n / N)

A window whose bound is below 5 is dropped. The rest get the exact value. Windows at or above 5 go to GTS unchanged.

## What was tested

| Check | Result |
|---|---|
| Benchmark replay: 469,350 windows (105 background, 945 simulated searches) | same windows sent as GTS, 0 mismatches |
| Simulated bursts found by the full search | 544 of 544 kept |
| 20 faintest short GBM triggers: 19 found by the full search | 19 of 19 kept |
| The same bursts dimmed | 85 of 85 kept |
| 8,700 hostile windows against the original Python code (nearly empty data, spikes, extreme units and dynamic range, signals at the cutoff) | 0 wrongly dropped |
| Windows skipped on background | 91% |
| Scoring time on background in this simplified benchmark, original Python GTS, one core | about 3x less (about 3 s to 1 s per 447-window search) |

Bursts and thresholds are those of the main README. The real-burst rows were run with an earlier, slightly tighter bound (0.343 in place of log 2). That could only drop more windows, not fewer, and its exact stage was the same formula. `python -m unittest discover -s tests` checks the code against a direct loop-by-loop implementation of the first pass.

## Full GTS program

The unmodified public GTS command-line program was run with and without the lossless first pass, on one core, for five real GBM bursts at default settings (4,629 windows each). Quiet windows were filled in from the batched first pass, so every output was still produced.

| Stage | Original, 5 runs | Lossless, 5 runs | Speed-up |
|---|---|---|---|
| Scoring | 208 s | 101 s | 2.1x |
| Search loop | 398 s | 257 s | 1.55x |
| Up to saved results | 427 s | 285 s | 1.5x |
| Whole program with plots | 777 s | 632 s | 1.2x |

All 28 saved numeric fields agreed in all 23,145 windows (relative and absolute tolerance 1e-8), and so did the final candidates. Per-burst times are in `data/pipeline_results.csv`.

Inputs were event files rebuilt from the archive photon counts in 64 ms bins. One burst, bn240328515, was repeated with the raw archive files. They held the same photons bin for bin, and the speed-ups were 1.9x, 1.5x, 1.5x and 1.3x for the same four stages, again with no mismatches. The five runs used the first published version of the screen and the raw-file run used the current one. Both sent the same 662 windows of bn240328515 to the second pass.

The gain depends on the size of the search. In a separate check on two raw-data intervals with only 623 windows each, scoring was 1.6x to 2.1x faster and the search loop 1.2x to 1.3x, but the whole program was at most 1% faster, because loading data and drawing plots dominated.

Two changes applied to both versions: response file names are rounded instead of truncated, and map coastlines were not drawn. The integration code used for these runs is not part of this repository.

## Limits

- "Lossless" means the same answer as the full search. It does not mean every real burst is found.
- It holds for detection thresholds at or above the pre-threshold, with matching gamma and pre-threshold, up to floating-point rounding.
- Windows sharing one response are processed together. If the response changes, call it again.
- In nearly empty windows the original first pass gives an undefined score (NaN) and still goes on to the second pass. Such windows are kept here too, and never count as detections. The first published version dropped them, which lost no detections.
- The allowance for rounding grows with the size of the terms. It is an estimate, not a formal error bound.
- Tested on the public GTS program, not on NASA's internal operational setup.
- Batching a pre-filter is a standard idea. No claim of novelty is made.
