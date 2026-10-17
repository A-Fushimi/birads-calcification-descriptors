# Particle-count sensitivity analysis

## A. Does the contrast filter remove particles selectively by class?

| Class | Lesions | Median particles | Median shape-eligible | Median eligible fraction |
|---|---:|---:|---:|---:|
| punctate | 59 | 24.5 | 12.5 | 0.49 |
| pleomorphic | 448 | 35.2 | 17.0 | 0.50 |
| fine-linear-branching | 54 | 85.0 | 36.0 | 0.53 |

If the eligible fraction is equivalent across classes, the signal-to-noise filter is not removing punctate particles preferentially; the difference in absolute count then reflects how many particles the lesions contain, not how faint they are.

## B. punctate versus pleomorphic, stratified by shape-eligible particle count

### Shape-eligible particles 5-15 (the punctate-equivalent range)

| Feature | AUC | 95% CI | p | n |
|---|---:|---|---:|---|
| Elongation (median) | 0.531 | [0.38, 0.66] | 0.6377 | 21/175 |
| Elongation CV | 0.538 | [0.40, 0.69] | 0.5867 | 21/175 |
| Solidity (median) | 0.414 | [0.27, 0.58] | 0.2259 | 21/175 |
| Monomorphism index | 0.486 | [0.34, 0.63] | 0.8421 | 21/175 |
| Size CV | 0.463 | [0.33, 0.60] | 0.5792 | 21/175 |

### Shape-eligible particles 15-30

| Feature | AUC | 95% CI | p | n |
|---|---:|---|---:|---|
| Elongation (median) | 0.458 | [0.28, 0.65] | 0.6332 | 12/105 |
| Elongation CV | 0.600 | [0.41, 0.78] | 0.2574 | 12/105 |
| Solidity (median) | 0.345 | [0.18, 0.52] | 0.0755 | 12/105 |
| Monomorphism index | 0.332 | [0.19, 0.48] | 0.0535 | 12/105 |
| Size CV | 0.694 | [0.55, 0.83] | 0.0225 | 12/105 |

### Shape-eligible particles 30 or more

| Feature | AUC | 95% CI | p | n |
|---|---:|---|---:|---|
| Elongation (median) | 0.518 | [0.34, 0.68] | 0.8256 | 16/145 |
| Elongation CV | 0.472 | [0.31, 0.65] | 0.7136 | 16/145 |
| Solidity (median) | 0.527 | [0.40, 0.66] | 0.7446 | 16/145 |
| Monomorphism index | 0.409 | [0.24, 0.60] | 0.2434 | 16/145 |
| Size CV | 0.603 | [0.42, 0.76] | 0.1874 | 16/145 |

## C. fine-linear-branching versus pleomorphic, stratified by shape-eligible particle count

### Shape-eligible particles 5-15 (the punctate-equivalent range)

| Feature | AUC | 95% CI | p | n |
|---|---:|---|---:|---|
| Elongation (median) | 0.340 | [0.14, 0.56] | 0.0840 | 12/175 |
| Elongation CV | 0.546 | [0.36, 0.74] | 0.6182 | 12/175 |
| Solidity (median) | 0.296 | [0.18, 0.43] | 0.0250 | 12/175 |
| Monomorphism index | 0.657 | [0.47, 0.85] | 0.0840 | 12/175 |
| Size CV | 0.316 | [0.07, 0.55] | 0.0385 | 12/175 |

### Shape-eligible particles 15-30

| Feature | AUC | 95% CI | p | n |
|---|---:|---|---:|---|
| Elongation (median) | - | too few lesions | - | 8/105 |
| Elongation CV | - | too few lesions | - | 8/105 |
| Solidity (median) | - | too few lesions | - | 8/105 |
| Monomorphism index | - | too few lesions | - | 8/105 |
| Size CV | - | too few lesions | - | 8/105 |

### Shape-eligible particles 30 or more

| Feature | AUC | 95% CI | p | n |
|---|---:|---|---:|---|
| Elongation (median) | 0.237 | [0.14, 0.34] | 0.0005 | 32/145 |
| Elongation CV | 0.712 | [0.61, 0.81] | 0.0005 | 32/145 |
| Solidity (median) | 0.440 | [0.34, 0.55] | 0.3093 | 32/145 |
| Monomorphism index | 0.472 | [0.38, 0.56] | 0.6212 | 32/145 |
| Size CV | 0.425 | [0.32, 0.53] | 0.1784 | 32/145 |

