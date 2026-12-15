# Authorized input interface

This interface accepts inputs that the caller has already prepared under their own
permissions. It contains no instrument-scoring implementation or example protected
configuration. Do not upload your private input archive to this repository.

## Python interface

`Study(scales, calibration, pool_size, criterion_a=None, criterion_b=None,
features=None, feature_decimals=None)` accepts:

- `scales`: at least three dictionaries. The first two are deterministic controls.
  Each dictionary has `name`, `indices`, `responses`, and `threshold`.
- `indices`: a nonempty, unique integer vector indexing columns of the union pool,
  from zero to `pool_size-1`. The union of all scale indices must cover that pool.
  For the original analysis, renumber sorted original item IDs consecutively so
  that ties in endorsement rate still use the original ascending item order.
- `responses`: float matrix of persons by items of this scale; 1 means a point
  in the scored direction, 0 means no point, and NaN means missing. No item keys
  are inferred. Shared item positions must have consistent missingness across
  scales; scored values may differ where the custodian's authorized scoring does.
- `threshold`: a positive scalar or one unrounded raw-score threshold per person,
  no greater than the scale length. The engine uses its ceiling for classification
  and preserves the unrounded value for missed-case gap summaries.
- `calibration`: boolean vector, True for calibration and False for validation.
  Both groups must be nonempty. All arrays use the same person-row order. Perform
  eligibility filtering and preserve the original split before creating these
  inputs; the engine does not generate a new split or apply an instrument filter.
- `criterion_a`, `criterion_b`: optional, nonconstant boolean external-criterion
  vectors. If omitted, the corresponding exploratory criterion block is skipped.
- `features`: optional finite persons-by-features numeric matrix for the S6-style
  group comparison. Both external criteria must also be present to produce this
  optional block. `feature_decimals` optionally controls its display precision.

## NPZ interface

`ppsc.input_io.save_inputs(path, inputs)` stores this structure without pickle.
`load_inputs(path)` loads with `allow_pickle=False` and validates the input.

The archive contains `calibration`, a scalar JSON `metadata` string, and for each
zero-based scale index `i`: `indices_i`, `responses_i`, `threshold_i`. Optional
arrays are `criterion_a`, `criterion_b`, and `features`. Metadata contains
`pool_size`, `scale_names`, and `feature_decimals`. Do not include IDs or personal
metadata; alignment is by row position.

The included synthetic archive demonstrates this schema. Its binary scored values
are invented indicators, not answers associated with any real question text.
The output file names T6/T7 denote generic criterion A/B blocks in this release.

## Outputs

`table_cells.json` contains aggregate table blocks and analysis metadata.
`validation_metrics.csv` contains one aggregate row per rule condition.
`external_metrics.csv` contains aggregate criterion metrics and paired AUC
intervals. `sigma_bootstrap.csv` contains resampled dispersion estimates.
These outputs concern the supplied input dataset; none should be automatically
published when the inputs are sensitive.

The reference analysis uses process-global output/bootstrap settings. Run separate
analyses sequentially, or in separate processes and output directories.
