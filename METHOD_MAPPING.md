# Method and manuscript mapping

This release preserves the mathematical calculations from the reference analysis
used for the accompanying manuscript. It separates a reusable method from the
restricted inputs needed to reproduce empirical results.

| Manuscript component | Implementation | Preserved details |
|---|---|---|
| Eq. 2, item-specific SC | `tail_arrays`, `Study.evaluate` | Exact Poisson-binomial suffix upper tails, not a binomial approximation; stop when predictive probability is no greater than alpha |
| Eq. 3, shifted probabilities | `logit_clipped`, `Study.pp_tables` | Clip baseline rates only for PP-SC to [0.01, 0.99], then add an individual logit offset |
| Eq. 4, sequential posterior | `prediction_grid`, `Study.pp_tables` | Normal prior; grid step 0.10; half-range at least max(8, 8 sigma); half weights at endpoints; use only the within-scale administered prefix |
| Eq. 5, calibration of sigma | `gh`, `Study.fit_sigma`, `Study.estimate` | Sum scale-specific log marginal likelihoods across target scales; 31 Hermite nodes; scalar search over [0.2, 2.0]; re-estimate rates and sigma in 1,000 subject bootstrap resamples |
| Deterministic and probabilistic bounds | `Study.evaluate` | Attained threshold and deterministic futility take priority; two control scales always use countdown; positive target scales are completed except under SPRT |
| Item ordering and overlap | `Study.make_config`, `Study.evaluate` | Scale-specific ascending/descending endorsement rates; ties by ascending input pool position; count the union of required item positions once |
| Missing responses | `Study.__init__`, `Study.make_config` | Missing entries score zero during replay; available-case denominators for baseline rates; full-response post-hoc offsets omit missing entries |
| SPRT | `Study.make_config`, `Study.evaluate` | Elevated/non-elevated calibration groups; clip rates to [0.02,0.98]; original upper/lower likelihood-ratio bounds; original fallback to deterministic bounds if a calibration group has fewer than ten rows |
| Table 2 and S1-S4 | `analyze` | Both orders, nominal alpha grid, sigma sensitivity grid, extended SC levels, SPRT error-level grid, person-level agreement and scale-level misses |
| Table 3 | `analyze` | Exposure chi-square reference, underexposure <0.02, overexposure >0.20/>0.25, TOR normalized by mean distinct items |
| Tables 4-5 | `analyze` | Gap to the unrounded input threshold; gap events restricted to fully missed persons; separate person-level and scale-level miss denominators |
| Tables 6-7 | `auc`, `pair_auc`, `analyze` | AUC for the count of positive target scales; ties count one half; 1,000 paired subject resamples with seed 42; full-retained and validation-only analyses |
| Table S5 | `Study.posterior_offsets`, `analyze` | Full observed-response post-hoc offset summaries; these offsets never enter the stopping rule |
| Table S6 | `supplement_s6`, `welch_p` | Optional numeric features and group criterion; standardized group differences, Welch comparisons and association measures; R or equivalent SciPy backend |
| Figure 1 source points | `validation_metrics.csv` output | The eight alpha levels for SC and fitted-sigma PP-SC under each order; plotting/Word formatting is not required for the algorithms and is not bundled |

The bootstrap dispersion seed is 20261109. Rates are recomputed in each resample.
Prediction tables are cached separately by item order, scale, sigma and grid step.
The compressed prefix-score posterior is algebraically equivalent to the full
response-pattern Bernoulli likelihood: item-specific terms constant in the offset
cancel when weights are normalized. A direct-likelihood unit test checks this.

## Necessary interface changes

1. Data import, scoring keys, actual scale membership, norm conversion and the
   original eligibility/split assignments are not distributed. Their results are
   accepted as private, already-keyed inputs. No protected instrument configuration
   is reconstructed by the public code.
2. Pool size, scale names, thresholds, external criteria and numeric features are
   input arguments rather than embedded study constants. The first two scales are
   deterministic controls and the remaining scales are target scales. Private
   indices must preserve original item-number order for the original tie rule.
3. AUC handles an arbitrary number of target scales. Undefined kappa is returned
   as NaN for a degenerate dataset. These guards do not change the study results.
4. The public runner writes aggregate outputs only. It does not export row IDs,
   individual response records, individual verdicts, per-person offsets or required
   item masks. Aggregate outputs computed from sensitive inputs still require a
   separate disclosure review and must remain outside the public repository.
5. The original dispersion estimate, bootstrap sample, endorsement probabilities,
   norms and study-result tables are not embedded in the release. Reproduction of
   empirical numerical values requires the restricted original inputs.

## Local validation boundary

During preparation, the generalized engine was checked locally against all 149
archived reference conditions. Classifications and required-item masks matched
exactly. Fifteen aggregate table blocks also matched the reference analysis.
The original dispersion estimator and subject-bootstrap procedure are preserved.
The deterministic table comparison reused the archived bootstrap interval rather
than claiming a new independent 1,000-resample empirical bootstrap run.

No private records, reference result files, private audit scripts or instrument
configurations are included here. The tests in this repository use only synthetic
inputs and independently computed probability identities.
