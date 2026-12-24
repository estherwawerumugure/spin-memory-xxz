# Simulation protocol and data dictionary

## Paired design

For lengths 8, 10 and 12, seeds 100–123 and strengths 0.75, 3 and 7, generate L independent uniform values using NumPy default_rng(seed). Multiply them by W. The seed is reused between interaction settings, strengths and lengths. Thus an 8-site field is a prefix of the corresponding longer field. Conditional comparisons use entire seeds. Levels, sites, clock times and parameter combinations are not independent observations.

The initial alternating configuration is the same for the two Hamiltonians. Its diagonal energy changes with Δ. Holding the pattern fixed cannot also ensure matched energy density or equal spectral percentile. No claim about equal-temperature thermal ensembles follows.

The main trajectories have 145 times, zero followed by 144 geometrically spaced points from 0.05 to 80. The main statistic is the difference between late (40 to 80) and early (5 to 10) averages, first within each trajectory, then interacting minus free within each matched seed. The default average integrates over log time and divides by the log width. Linear-time averages are included separately. Interpolate the endpoints in the selected time coordinate.

A bootstrap samples whole seed contrasts with replacement, 5,000 times at fixed sample size, using generator seed 2801. Bounds are the 2.5th and 97.5th percentiles of resampled means. They are pointwise intervals. No multiplicity correction is applied. This exploratory protocol quantifies field sampling variability only.

For the separate strong-field repeat use seeds 600–647 at L = 12, W = 7. Compute 101 samples over 5–10 and 801 over 40–80 with uniform step 0.05. The windows are integrated separately in log time, without bridging the long gap. The repeated study changes both the seeds and sampling resolution. It cannot uniquely attribute differences to either change.

## Archive

The states directory contains 144 separate compressed NumPy files for all 12-site screening histories. Each file is about one megabyte. Names encode seed, disorder and interaction, for example s101_W3_D1.npz. Every row of the state array is the full zero-magnetization wavefunction at one time.

| Key | Shape | Meaning |
|---|---|---|
| psi | 145 × 924 | Complex64 amplitudes, time by basis index |
| basis | 924 | Unsigned 16-bit product-state labels in increasing integer order |
| times | 145 | Time in inverse exchange units |
| h | 12 | Actual local fields, including the W multiplier |
| delta | scalar | Interaction setting |
| local | 145 × 12 | Local z expectation values from working precision |
| charges | 145 × 7 | Probabilities for zero to six up spins on the left |

~~~python
import numpy as np
from spinmemory.chain import Sector
with np.load('results/states/s101_W3_D1.npz',allow_pickle=False) as f:
    model=Sector(12)
    np.testing.assert_array_equal(f['basis'],model.states)
    obs=model.observe(f['psi'].astype(complex))
    print(f['times'][-1],obs['entropy'][-1],obs['memory'][-1])
~~~

The smaller chains and replication contribute observables only. Their states can be recreated with the solver. The full state bank is useful for testing alternative bipartitions, overlap statistics, two-point functions and amplitude distributions without repeating the diagonalization.

## Tables

| File | Rows | Meaning |
|---|---:|---|
| observations.csv | 62,640 | Seven measurements per chain and output time |
| checks.csv | 432 | Norm and energy errors, eigenbasis participation, diagonal memory, initial energy and largest free-fermion disagreement |
| curves.csv | 2,610 | Mean trajectories across main seeds |
| paired.csv | 3,024 | Changes and pairing by metric, weighting and condition |
| effects.csv | 126 | Means, bootstrap limits, median and positive count |
| repeat.csv | 288 | Six observables for each of 48 new fields |
| repeat_summary.csv | 6 | Repeat means and bootstrap estimates |
| quadrature.csv | 48 | Exact linear-time memory averages and two numerical integrations |

Blank free_error values indicate that the independent orbital calculation does not apply. Subscripts 0 and 1 mark the value of Δ. The positive column counts strictly positive seed contrasts.

## Rebuild and audit

Run reproduce.py from the root. The order is simulate, analyze, quadrature, repeat, audit, report and manifest. Each stage accepts a directory argument, for example python audit.py results. The report text describes the original experiment. Revise numerical statements before reporting a modified run.

The audit reloads every state file, checks all time-point norms and recomputes seven measurements plus the local and charge profiles at five selected times per history. Compression to complex64 limits the accuracy of re-analysis. The precise conservation errors in checks.csv were calculated before compression. The bundled manifest checks integrity within this distribution. Across platforms, linear algebra routines and PDF metadata may vary.
