# Expected results for the independent synthetic examples

These values were obtained by running both included synthetic profiles with the
full 1,000-bootstrap settings. The generator seed is fixed. All values below are
synthetic: they are not empirical study results, fitted empirical parameters or
evidence that the examples reproduce the paper's numerical findings.

SC and PP-SC use alpha = 0.01; PP-SC uses its synthetic calibration estimate of
sigma. SPRT uses beta = 0.01 and alpha0 = 0.05. Person misses count reference-positive
rows for which all target scales are declared negative. Scale misses count all
missed positive target-scale classifications, including those in persons still
positive on another scale.

## Compact example

Calibration sigma: 0.78076599. Validation reference-positive persons: 47; reference-positive scale classifications: 95.

| Rule | Order | Mean items | Items saved | Person misses | Scale misses | Specificity |
|---|---|---:|---:|---:|---:|---:|
| Countdown | asc | 45.6625 | 4.8698% | 0/47 | 0 | 100.0000% |
| SC | asc | 44.0750 | 8.1771% | 0/47 | 1 | 100.0000% |
| PP-SC | asc | 43.4500 | 9.4792% | 0/47 | 0 | 100.0000% |
| SPRT | asc | 36.7375 | 23.4635% | 0/47 | 0 | 90.9091% |
| Countdown | desc | 44.2500 | 7.8125% | 0/47 | 0 | 100.0000% |
| SC | desc | 41.9500 | 12.6042% | 0/47 | 3 | 100.0000% |
| PP-SC | desc | 41.8125 | 12.8906% | 0/47 | 0 | 100.0000% |
| SPRT | desc | 39.2250 | 18.2812% | 0/47 | 0 | 93.9394% |

## Long example

Calibration sigma: 0.83566350. Validation reference-positive persons: 89; reference-positive scale classifications: 246.

| Rule | Order | Mean items | Items saved | Person misses | Scale misses | Specificity |
|---|---|---:|---:|---:|---:|---:|
| Countdown | asc | 172.7375 | 4.0347% | 0/89 | 0 | 100.0000% |
| SC | asc | 134.3562 | 25.3576% | 0/89 | 33 | 100.0000% |
| PP-SC | asc | 141.5938 | 21.3368% | 0/89 | 2 | 100.0000% |
| SPRT | asc | 95.2875 | 47.0625% | 0/89 | 1 | 77.4648% |
| Countdown | desc | 170.2500 | 5.4167% | 0/89 | 0 | 100.0000% |
| SC | desc | 122.3125 | 32.0486% | 0/89 | 38 | 100.0000% |
| PP-SC | desc | 132.5250 | 26.3750% | 0/89 | 1 | 100.0000% |
| SPRT | desc | 98.2625 | 45.4097% | 2/89 | 8 | 90.1408% |

## Interpretation and reproducibility checks

Both examples completed all 149 rule conditions and all 112 fine-grid comparisons.
Across the grid checks, the 0.10 and 0.05 spacing produced identical classifications
and required-item sets. All principal classification metrics were finite and the
dispersion bootstrap contained 1,000 finite estimates in each example.

The longer example illustrates the intended scale-level trade-off: PP-SC misses
fewer positive scales than unadjusted SC while requiring more items. At this
operating point, however, both have zero person-level misses. The compact example
does not distinguish them at the person-miss level either. Neither example should
be presented as reproducing the empirical saving percentages, miss rates or
preferred item ordering. In these examples ascending order does not always save
more items than descending order. Those results depend on the independently
chosen generating structure, thresholds and overlap.

No simulation settings were selected or revised to force a favorable rule ranking
or to match empirical study results. This is an executable method demonstration,
not a systematically designed simulation validation study. Agreement with the
restricted reference analysis was checked separately, locally, without releasing
its data or configurations.
