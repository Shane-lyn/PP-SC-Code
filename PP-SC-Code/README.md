# Posterior predictive stochastic curtailment reference implementation

This repository implements the general-purpose analysis algorithms accompanying
the manuscript *A Termination Rule for Variable-Length MMPI Administration:
Stochastic Curtailment Based on a Posterior Predictive Probability*.

Repository: https://github.com/Shane-lyn/PP-SC-Code

The runnable example is a fully invented, multidimensional inventory. It contains
no instrument wording, scoring keys, real item numbers, real item-to-scale
mappings, normative scoring tables, empirical endorsement rates, fitted empirical
parameters, participant records, or empirical analysis outputs. The example is
not an anonymized, perturbed, resampled, or model-fitted copy of the study data.

## Install and run

Use Python 3.10 or newer. The release was checked with Python 3.13.

```text
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python run_example.py --quick
```

The quick run uses 20 bootstrap resamples for a short demonstration. To use the
manuscript's 1,000-resample analysis settings, run:

```text
python run_example.py
```

Both commands use only `examples/synthetic_data.npz`. Outputs appear in
`outputs/synthetic/`, which is excluded from version control. They are synthetic
results, not reproductions of the empirical values in the paper. No internet
connection, original dataset, test manual, or test-scoring software is needed.

For a longer inventory with 180 fictional items, seven overlapping scales and
six latent dimensions, use the second independent example:

```text
python run_example.py --long --quick --output outputs/synthetic_long
```

Omit `--quick` for its 1,000-bootstrap version. This structure was invented without
copying the size, memberships, scoring or normative configuration of any real test.

## What is implemented

- Deterministic countdown, item-specific Poisson-binomial SC, posterior predictive
  SC with a normally distributed person-level logit offset, and the SPRT.
- Calibration-only endorsement probabilities, within-scale item ordering, and
  dispersion estimation by 31-point Gauss-Hermite integration. Subject bootstrap
  resampling re-estimates both endorsement rates and dispersion.
- Posterior prediction by trapezoidal quadrature, positive-scale completion for
  countdown/SC/PP-SC, deterministic control scales, and a union of required item
  positions for counting shared items once.
- The nominal-level and dispersion grids, both item orders, the extended SC
  frontier and SPRT error-level grid, and checks with a finer integration grid.
- Classification agreement, item exposure/overlap, missed-case gap summaries,
  person/scale miss rates, ordinal AUC with paired bootstrap intervals, post-hoc
  offset summaries, and optional external-criterion group comparisons.

`METHOD_MAPPING.md` links these operations to manuscript equations and tables.
The core algorithms and aggregate table calculations were retained from the
study's reference analysis; instrument-dependent input handling was replaced.

## Example structure

The compact fictional inventory has 48 distinct items, five overlapping scales, and four
correlated latent dimensions. Every item loads on two or three dimensions. Each
scale therefore mixes content dimensions, and several items are shared between
scales. Two scales serve only as deterministic administration controls; three
scales enter the example's overall threshold classification. All names are toy
labels. There are no question texts or scoring-key tables.

The latent generator deliberately includes residual multidimensional structure
beyond the single offset used by PP-SC. It illustrates running and comparing the
rules under a heterogeneous structure; it does not establish robustness, clinical
validity, or a bound on the miss rate. The parameter alpha is a model-based
stopping cutoff, not a guaranteed empirical error rate.

## Using other authorized inputs

The library accepts **already-keyed 0/1 scored indicators**, integer pool positions,
and externally supplied thresholds. It cannot score a protected inventory from
raw answers. Licensed scoring, normative conversion, eligibility filtering and
original calibration/validation assignment stay outside this repository.

See `INPUT_SCHEMA.md`. To analyze your own authorized private input archive:

```text
python run_authorized_inputs.py --input /path/to/private_input.npz --output /path/to/private_results
```

Keep both paths outside the public repository. The private-input entry point
rejects output paths inside the repository. Original restricted inputs remain
necessary to reproduce the empirical numerical results; synthetic data exercise
the same algorithms without disclosing those inputs.

The original Welch comparisons used R. The Python implementation also provides
SciPy's equivalent summary-statistic Welch calculation. To use R instead, add
`--rscript /path/to/Rscript` to either entry point. Other calculations are unchanged.

## Files and preservation

- `ppsc/analysis.py`: reference algorithms and aggregate analyses.
- `ppsc/synthetic.py`: independent synthetic data generator.
- `ppsc/input_io.py`: non-pickle input archive reader/writer.
- `examples/`: synthetic inputs and their provenance.
- `examples/EXPECTED_RESULTS.md`: checked synthetic outputs and their interpretation.
- `tests/`: probability, sequencing, scoring-convention and interface checks.
- `tools/check_release.py`: allowlist and basic sensitive-content checks.
- `SHA256SUMS.txt`: integrity hashes of the release files.

Before uploading, run `python tools/check_release.py`. This is a bounded release
check, not a guarantee that arbitrary future files are safe to publish. Upload
only this release, not the original analysis workspace or any private results.
For a stable scholarly reference, preserve a tagged repository release and archive
that version in a DOI-providing repository. No repository URL or DOI is claimed
until the authors create the public record.

See `LICENSE_NOTICE.md` for rights information and `REFERENCES.md` for attribution.
