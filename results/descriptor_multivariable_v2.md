# Multivariable prediction of descriptor class — leakage-controlled reanalysis

Patient-grouped, stratified five-fold cross-validation repeated 20 times. Winsorisation and standardisation are fitted **within each training fold**. Confidence intervals are patient-level bootstrap (2,000 resamples) of the held-out predictions. Incremental value of the shape family is tested on paired held-out predictions from the same folds.


## Fine-linear-branching vs pleomorphic

| Feature set | features | lesions | patients | CV AUC | 95% CI (patient bootstrap) |
|---|---:|---:|---:|---:|---|
| shape | 7 | 484 | 446 | 0.725 | 0.637–0.809 |
| size+count | 5 | 484 | 446 | 0.604 | 0.521–0.682 |
| contrast | 4 | 484 | 446 | 0.497 | 0.408–0.587 |
| size+count+contrast | 9 | 484 | 446 | 0.558 | 0.468–0.645 |
| all (adds shape) | 16 | 484 | 446 | 0.687 | 0.600–0.766 |

Incremental value of the shape family on the same lesions (n = 484): AUC 0.558 → 0.687, difference +0.129 (95% CI +0.033 to +0.221, bootstrap p = 0.009).

## Punctate vs pleomorphic

| Feature set | features | lesions | patients | CV AUC | 95% CI (patient bootstrap) |
|---|---:|---:|---:|---:|---|
| shape | 7 | 482 | 445 | 0.519 | 0.437–0.605 |
| size+count | 5 | 482 | 445 | 0.579 | 0.494–0.665 |
| contrast | 4 | 482 | 445 | 0.472 | 0.387–0.559 |
| size+count+contrast | 9 | 482 | 445 | 0.580 | 0.491–0.663 |
| all (adds shape) | 16 | 482 | 445 | 0.526 | 0.443–0.604 |

Incremental value of the shape family on the same lesions (n = 482): AUC 0.580 → 0.526, difference -0.054 (95% CI -0.108 to -0.003, bootstrap p = 0.033).

## Amorphous vs pleomorphic

| Feature set | features | lesions | patients | CV AUC | 95% CI (patient bootstrap) |
|---|---:|---:|---:|---:|---|
| shape | 7 | 526 | 484 | 0.719 | 0.663–0.771 |
| size+count | 5 | 526 | 484 | 0.727 | 0.669–0.783 |
| contrast | 4 | 526 | 484 | 0.634 | 0.573–0.693 |
| size+count+contrast | 9 | 526 | 484 | 0.719 | 0.660–0.774 |
| all (adds shape) | 16 | 526 | 484 | 0.730 | 0.676–0.779 |

Incremental value of the shape family on the same lesions (n = 526): AUC 0.719 → 0.730, difference +0.012 (95% CI -0.016 to +0.039, bootstrap p = 0.435).
