# Robustness of the descriptor claims to detection sensitivity

The published detection gate (three median absolute deviations above local background) was lowered to two, recovering fainter particles, and every downstream step was left unchanged. Lesions present under both gates: **935** (published 940, sensitive 992).

Differences are paired on the same lesions, with patient-level bootstrap (2000 resamples) of the AUC difference.

| Comparison | Feature | AUC published | AUC sensitive | ΔAUC (95% CI) | Within ±0.10 |
|---|---|---:|---:|---|---|
| Fine-linear-branching vs pleomorphic | Elongation (median) | 0.262 | 0.289 | +0.027 (-0.023, +0.076) | yes |
| Fine-linear-branching vs pleomorphic | Elongation CV | 0.712 | 0.670 | -0.043 (-0.108, +0.028) | NO |
| Fine-linear-branching vs pleomorphic | Solidity (median) | 0.359 | 0.428 | +0.069 (+0.022, +0.112) | NO |
| Fine-linear-branching vs pleomorphic | Monomorphism index | 0.408 | 0.421 | +0.014 (-0.067, +0.091) | yes |
| Fine-linear-branching vs pleomorphic | Size CV | 0.507 | 0.521 | +0.014 (-0.066, +0.088) | yes |
| Punctate vs pleomorphic | Elongation (median) | 0.521 | 0.504 | -0.017 (-0.081, +0.048) | yes |
| Punctate vs pleomorphic | Elongation CV | 0.538 | 0.495 | -0.042 (-0.112, +0.029) | NO |
| Punctate vs pleomorphic | Solidity (median) | 0.429 | 0.448 | +0.018 (-0.045, +0.075) | yes |
| Punctate vs pleomorphic | Monomorphism index | 0.446 | 0.449 | +0.003 (-0.069, +0.079) | yes |
| Punctate vs pleomorphic | Size CV | 0.534 | 0.568 | +0.033 (-0.034, +0.108) | NO |

**Minimum detectable difference.** The median half-width of these intervals is 0.069, so a true shift smaller than roughly 0.07 AUC would not be distinguishable from zero here. "Stable" therefore means stable to within about 0.07, not exactly unchanged.

