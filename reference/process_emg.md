# Preprocess facial EMG data

Detect outliers, optionally interpolate isolated outlier bins, flag
contaminated epochs, apply baseline correction, and standardize clean
EMG values.

## Usage

``` r
process_emg(df, ivs, dv = "rms_value",
                             binrange_outlierdetection = 3:20,
                             z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                             interpolation_method = c("isolated bins", "none"),
                             binrange_excludeoutlier = binrange_outlierdetection,
                             baseline_method = c("subtraction", "division", "none"),
                             binrange_baseline = 3,
                             std_method = c("scale by pooled", "none", "zscore by pooled",
                                            "scale by epoch", "zscore by epoch"),
                             binrange_std = 4:13, diagnostic_mode = FALSE, show_progress = TRUE,
  subject_col = "Subject", channel_col = "channel",
                             epoch_col = "epoch_1based", bin_col = "bin_index_1based",
                             binsize = NULL, bin1_start = NULL,
                             bin_display = c("auto", "matrix", "compressed", "none"))
```

## Arguments

- subject_col:

  Character string naming the subject column (default `Subject`).

- channel_col:

  Character string naming the channel column (default `channel`).

- epoch_col:

  Character string naming the epoch column (default `epoch_1based`).

- bin_col:

  Character string naming the bin column (default `bin_index_1based`).

- df:

  A nonempty data frame with `Subject`, `channel`, `epoch_1based`,
  `bin_index_1based`, the condition columns in `ivs`, and a numeric EMG
  column. Epoch IDs must be positive integers; bin indices may be any
  finite integers, including zero and negative values. Within each
  subject and channel, an epoch must belong to one condition combination
  and each bin must occur at most once. Grouping identifiers must not be
  missing.

- ivs:

  Character vector of condition column names. Use `character(0)` to pool
  across conditions.

- dv:

  Name of any numeric EMG column to process (default `"rms_value"`).

- binrange_outlierdetection:

  Finite integer bins used to compute z-scores (including zero and
  negative bins).

- z_thresholds:

  Four nonnegative numeric thresholds, in order RMSz1 to RMSz4. Use
  `Inf` to prevent a metric from flagging an outlier.

- interpolation_method:

  `"isolated bins"` (default) replaces an outlier flanked by two
  non-outlier rows in the same epoch with their mean; `"none"` leaves
  values and flags unchanged.

- binrange_excludeoutlier:

  Bins used to flag contaminated epochs. Defaults to the detection
  range. An empty numeric vector disables epoch exclusion.

- baseline_method:

  `"subtraction"` (default), `"division"`, or `"none"`.

- binrange_baseline:

  Bins used to estimate each epoch's baseline mean. May be empty when
  baseline correction is disabled.

- std_method:

  `"scale by pooled"` (default), `"zscore by pooled"`,
  `"scale by epoch"`, `"zscore by epoch"`, or `"none"`.

- binrange_std:

  Bins retained in the output and used for standardization.

- diagnostic_mode:

  Logical scalar, reserved for future use; currently has no effect.

- show_progress:

  Logical scalar; report processing stages and counts with messages when
  `TRUE`.

- binsize:

  Optional positive bin duration in milliseconds.

- bin1_start:

  Optional start time of bin 1 in milliseconds.

- bin_display:

  Overview mode: auto, matrix, compressed, or none. Auto adapts to
  console width.

## Value

An ungrouped tibble with one row per input bin in `binrange_std`, sorted
by subject, channel, condition, epoch and bin. In addition to input
columns, it contains `dvvalue`, the four z-scores, `is_outlier`,
neighboring values and flags, `value_interpolated`,
`is_outlier_interpolated`, `epoch_contains_outlier`,
`epoch_contains_outlier_interpolated`, `BL`, `BL_interpolated`, `BC`,
`value_BC_interpolated`, `value_clean_std`, and method labels (`dv`,
`interpolation_method`, `baseline_method`, `std_method`). Pooled methods
add `value_mean_clean_MEAN` and `value_mean_clean_SD`; epoch methods add
`value_clean_MEAN` and `value_clean_SD`.

## Details

With show_progress = TRUE, the bin overview reports available and
selected bins, missing bins, and exact ranges. When both timing
arguments are given, intervals use bin starts and exclusive ends in
milliseconds. Large ranges are compressed graphically, not numerically.
Inconsistent detection, baseline, and standardization ranges warn
without changing the requested ranges. Set bin_display = "none" to
suppress the overview.

Outlier detection is performed before interpolation and baseline
correction. Interpolation uses neighboring rows ordered by bin index,
even if indices are not consecutive. Missing outlier flags are not
treated as FALSE for interpolation. An epoch is contaminated if any flag
is TRUE in the exclusion range; unknown flags alone do not trigger
exclusion.

Baselines are estimated within subject, channel and epoch separately for
original and interpolated values, ignoring missing EMG values.
Contaminated epochs remain in the output but their `value_clean_std` is
set to NA. For pooled standardization, clean epochs are averaged by
subject, channel, condition and bin. The mean and sample SD of these
averages are then computed within subject and channel. For epoch-based
standardization, the mean and sample SD are computed across clean epochs
at each subject/channel/bin, pooling conditions. Scaling divides by SD;
z-scoring also subtracts the mean. Missing baselines, zero baselines for
division, and undefined or zero SDs produce warnings; arithmetic results
(including NaN/Inf) are not silently replaced.

## See also

[`mark_emg_outliers()`](https://henkvs.github.io/fEMGprep/reference/mark_EMG_outliers.md)

## Examples

``` r
df <- expand.grid(Subject = 1, channel = "corrugator", epoch_1based = 1:6,
                  bin_index_1based = 1:20, condition = "A")
df$rms_value <- sqrt(seq_len(nrow(df)))
out <- process_emg(df, ivs = "condition", show_progress = FALSE)
```
