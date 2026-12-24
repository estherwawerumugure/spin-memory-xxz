# Research exercises for Esther

These are proposed extensions. They are separate from the reported results. Save your predictions, implementation, failed approaches and conclusions in a new branch so a reviewer can see your own work.

## 1. Is memory the same as returning to the initial state?

Use an alternating string with one pair of opposite neighboring spins exchanged. Its overlap with the original string is zero. Show that its staggered memory is 1 − 4/L. For L = 12 this remains two thirds. Test the result by constructing the corresponding one-hot vector in the archived basis. Compare return probability with memory in the data at W = 3 and explain where they separate.

## 2. What if the cut moves?

Generalize the Schmidt block index map to a cut after ℓ sites. Allowed particle counts range from max(0, L/2 − (L − ℓ)) to min(ℓ, L/2). The blocks are now rectangular. Check that left and right entropies agree for each pure state. Test cuts 3, 4, 5 and 6 on the same 24 field pairs. Record whether a positional effect survives after normalizing by the smaller region's maximum entropy.

## 3. Are extreme samples driving the result?

Before rerunning the strong-field case, choose a robust statistic and a second field distribution. Compare mean, median and trimmed mean using the same realization-level contrast. Retain negative values. Quantify the relationship between the central field mismatch and the response. Split exploratory and validation seeds so selection on one sample does not determine how the validation result is reported.

## 4. Is slow growth compatible with several models?

Fit constant, logarithmic and weak power-law curves over explicitly stated windows. Hold out a later interval for prediction. Refit entire trajectories within field bootstrap draws. Do not fit independent errors at individual time points. Report the prediction error and sensitivity to the lower time cutoff. Reaching the finite-size entropy ceiling can bias every fit.

## 5. Can the reference solver be outgrown?

For L = 14, skip dense diagonalization and use the sparse Hamiltonian with scipy.sparse.linalg.expm_multiply. Test small evenly spaced windows first. Record wall time, memory use, state norm and energy conservation. Compare against the existing solver at L = 10 before attempting L = 14. The current command-line interface deliberately caps dense calculations at 12 sites.

## Discussion prompts

- Why does the off-diagonal matrix element equal one half?
- Why does total magnetization conservation make the left density matrix block diagonal?
- Which claim would require an actual infinite-size extrapolation?
- What makes linear-time averaging analytically tractable for memory but not for entropy?
- Why would failure to resolve a change in memory be different from establishing equivalence?

The report and code are AI-assisted starting materials. In an application, describe only the work you personally carried out, including any tools used and the checks you can explain.
