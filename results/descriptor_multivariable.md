# Multivariable prediction of BI-RADS descriptor class (CBIS-DDSM)

L2-penalised logistic regression, 5-fold cross-validation repeated 20 times. AUC is computed on held-out predictions; the interval is the 2.5–97.5th percentile across repetitions.


## Fine-linear-branching vs pleomorphic  (n = 99 vs 802)

| Feature set | features | CV AUC | 95% range |
|---|---:|---:|---|
| shape | 7 | 0.709 | 0.696–0.720 |
| size+count | 5 | 0.582 | 0.560–0.596 |
| contrast | 4 | 0.496 | 0.471–0.526 |
| size+count+contrast | 9 | 0.558 | 0.540–0.586 |
| all (adds shape) | 16 | 0.700 | 0.679–0.720 |

## Punctate vs pleomorphic  (n = 117 vs 802)

| Feature set | features | CV AUC | 95% range |
|---|---:|---:|---|
| shape | 7 | 0.515 | 0.488–0.541 |
| size+count | 5 | 0.608 | 0.580–0.627 |
| contrast | 4 | 0.440 | 0.412–0.475 |
| size+count+contrast | 9 | 0.594 | 0.572–0.617 |
| all (adds shape) | 16 | 0.561 | 0.530–0.591 |

## Amorphous vs pleomorphic  (n = 179 vs 802)

| Feature set | features | CV AUC | 95% range |
|---|---:|---:|---|
| shape | 7 | 0.702 | 0.696–0.709 |
| size+count | 5 | 0.716 | 0.709–0.722 |
| contrast | 4 | 0.617 | 0.604–0.625 |
| size+count+contrast | 9 | 0.715 | 0.703–0.727 |
| all (adds shape) | 16 | 0.727 | 0.717–0.739 |

## Interpretation

For fine-linear-branching, shape features alone carry the classification. For the punctate–pleomorphic contrast, shape features alone perform close to chance, and adding them to size, count and contrast does not improve prediction: the descriptor distinction is not encoded in particle geometry.

