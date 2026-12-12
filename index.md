# fEMGprep

Preprocess binned facial electromyography (fEMG) data: detect outliers,
interpolate isolated outlier bins, flag contaminated epochs,
baseline-correct, and standardize clean values.

## Installation

``` r

# install.packages("pak")
pak::pak("henkvs/fEMGprep")
```

To install a local development copy, run `devtools::install()` from the
package root.

## Input and example

Provide one row per subject, channel, epoch and bin. Required
identifiers are `Subject`, `channel`, `epoch_1based` and
`bin_index_1based`. Epoch IDs must be unique across conditions within
each subject/channel; condition values must be constant within an epoch.
Specify condition columns with `ivs` (or use `character(0)` to pool
conditions). EMG values must be numeric; missing values are permitted.

``` r

library(fEMGprep)
set.seed(42)
df <- expand.grid(Subject = 1:20, channel = "corrugator", epoch_1based = 1:50,
                  bin_index_1based = 1:20)
df$condition <- ifelse(df$epoch_1based <= 26, "A", "B")
df$rms_value <- runif(nrow(df), 1, 20)

# Add a smooth corrugator response in condition B
df$rms_value <- df$rms_value + 
  ifelse(df$condition == "B", 1.5 * exp(-0.5 * ((df$bin_index_1based - 9) / 2)^2), 0)

out <- process_emg(df, ivs = "condition", dv = "rms_value",
                        binrange_outlierdetection = 3:20, binrange_baseline = 3,
                        binrange_std = 4:13, std_method = "scale by pooled")
head(out)

plot_emg(out)
```

[`mark_emg_outliers()`](https://henkvs.github.io/fEMGprep/reference/mark_EMG_outliers.md)
can also be used independently to obtain the four z-scores and outlier
flags without baseline correction or standardization.

## Processing decisions

- Outlier detection uses value and derivative z-scores within and across
  epochs. Bins outside the detection range have unknown flags (`NA`).
  Unknown flags alone do not cause epoch exclusion.
- Isolated flagged bins can be interpolated using their two neighboring
  non-outlier rows; contaminated epochs are identified after
  interpolation.
- Baseline correction is applied within each epoch, separately for the
  original and interpolated values.
- Pooled standardization uses the distribution of condition/bin means
  within subject/channel. Epoch-based standardization uses the
  distribution across epochs at each subject/channel/bin, pooling
  conditions.
- The output retains only `binrange_std`. Contaminated epochs remain
  present, but their `value_clean_std` is missing. Zero or undefined
  standard deviations and invalid baselines produce warnings rather than
  silently changing the formulas.

The progress report includes the percentage of input epochs rejected
after interpolation and the percentage of observed analysis bins with
non-finite final values. Each is reported overall and as the unweighted
mean and range across observed subject/channel/condition combinations
(all `ivs`). Bins outside `binrange_std` and absent rows are not counted
as unusable analysis bins.

Use `show_progress = FALSE` to suppress processing messages. Warnings
and errors remain visible. See
[`?process_emg`](https://henkvs.github.io/fEMGprep/reference/process_emg.md)
and
[`?mark_emg_outliers`](https://henkvs.github.io/fEMGprep/reference/mark_EMG_outliers.md)
for details.

The bin overview adapts to console width. Supply
`binsize = 100, bin1_start = -500` to report exact time intervals in
milliseconds. Use `bin_display = "matrix"`, `"compressed"`, or `"none"`
to override the default `"auto"`. Range consistency warnings remain
active even when the display is suppressed.

## Understanding the output

Each row is one observed analysis bin, not one epoch. The result is an
ungrouped tibble sorted by subject, channel, condition(s), epoch and
bin. The reference follows calculation order for a fresh input; existing
column positions can differ. The final value_clean_std is initialized
before standardization statistics are calculated and then overwritten
with the final result.

The columns are listed individually below. Method labels and
intermediate values are retained to make preprocessing auditable.
**`value_clean_std` is the final dependent variable.**

### Input columns

| Column | Meaning |
|----|----|
| `Subject` | Participant identifier (copied from the input). |
| `channel` | EMG channel or muscle identifier (copied from the input). |
| `epoch_1based` | Positive integer epoch identifier, unique across conditions within each subject/channel. |
| `bin_index_1based` | Positive integer time-bin index within an epoch; only observed bins in binrange_std are returned. |
| `ivs (each named column)` | Condition identifier(s), copied from the input; constant within each subject/channel/epoch. |
| `rms_value` | Original root mean square EMG amplitude, if supplied; used when `dv = "rms_value"`. |
| `mav_value` | Original mean absolute EMG amplitude, if supplied; used when `dv = "mav_value"`. |
| `Other input columns` | Retained as supplied unless their names are generated by the pipeline; e.g., conditionbin, if present, is not computed here. |

### 1. Outlier detection

| Column | Meaning |
|----|----|
| `RMSz1` | Signed z-score of original EMG amplitude across selected bins within the same subject/channel/condition/epoch. |
| `RMSz2` | Signed z-score of the first difference in EMG amplitude across selected bins within that epoch. |
| `RMSz3` | Signed z-score of original EMG amplitude across epochs at the same subject/channel/condition/bin. |
| `RMSz4` | Signed z-score of the first difference across epochs at the same subject/channel/condition/bin. |
| `is_outlier` | TRUE if any absolute z-score strictly exceeds its corresponding threshold; FALSE if all four comparisons are FALSE; NA otherwise. |

### 2. Interpolation

| Column | Meaning |
|----|----|
| `dvvalue` | Original amplitude copied from the column selected by dv, before any processing. |
| `interpolation_method` | Requested interpolation method: “isolated bins” or “none”. |
| `prev_outlier` | Original is_outlier flag of the previous observed row within the epoch; NA at the first row or if the previous flag is unknown. |
| `next_outlier` | Original is_outlier flag of the next observed row within the epoch; NA at the last row or if the next flag is unknown. |
| `prev_value` | Original dvvalue in the previous observed row within the epoch; NA if absent or missing. |
| `next_value` | Original dvvalue in the next observed row within the epoch; NA if absent or missing. |
| `value_interpolated` | Mean of prev_value and next_value for an isolated TRUE flag flanked by two FALSE flags when interpolation is enabled; otherwise dvvalue. |
| `is_outlier_interpolated` | FALSE for a bin selected for interpolation; otherwise its original is_outlier flag. FALSE does not itself guarantee a finite amplitude. |

### 3. Epoch exclusion and baseline correction

| Column | Meaning |
|----|----|
| `epoch_contains_outlier` | TRUE if any original is_outlier flag is TRUE in binrange_excludeoutlier within the epoch; repeated on all its rows. |
| `epoch_contains_outlier_interpolated` | TRUE if any is_outlier_interpolated flag remains TRUE in binrange_excludeoutlier; determines whole-epoch rejection. |
| `BL` | Mean of original dvvalue in binrange_baseline within the epoch, ignoring missing values. |
| `BL_interpolated` | Mean of value_interpolated in binrange_baseline within the epoch, ignoring missing values. |
| `BC` | Original amplitude after baseline correction: dvvalue minus BL for subtraction, divided by BL for division, or unchanged for none. |
| `value_BC_interpolated` | Interpolated amplitude after the same correction using BL_interpolated; calculated even for rejected epochs. |
| `baseline_method` | Requested baseline correction method: “subtraction”, “division” or “none”. |

### 4–5. Analysis-bin selection and standardization

| Column | Meaning |
|----|----|
| `value_clean_std` | Final analysis value: value_BC_interpolated masked to NA for rejected epochs, then optionally standardized as below. Rejected epochs remain NA; other non-finite results may occur. |
| `value_mean_clean_MEAN` | Pooled methods only: mean of the clean condition/bin averages within each subject/channel. |
| `value_mean_clean_SD` | Pooled methods only: sample SD of the same clean condition/bin averages within each subject/channel. |
| `value_clean_SD` | Epoch methods only: sample SD of clean baseline-corrected values across epochs at each subject/channel/bin, pooling conditions. |
| `value_clean_MEAN` | Epoch methods only: mean of the same clean baseline-corrected values across epochs at each subject/channel/bin. |
| `dv` | Name of the selected original amplitude column (“rms_value” or “mav_value”). |
| `std_method` | Requested standardization method: “scale by pooled”, “zscore by pooled”, “scale by epoch”, “zscore by epoch” or “none”. |

### Calculation details

Outlier z-scores use only binrange_outlierdetection and the sample SD.
First differences are current minus previous selected amplitude (not
divided by time). The first selected bin has no derivative. Outside the
detection range all four scores and is_outlier are NA; missing or
undefined scores can also occur inside it. The RMSz names are retained
even when MAV is selected.

Interpolation uses original neighboring observed rows, not necessarily
consecutive bin indices; it does not interpolate runs of adjacent
flagged bins or use unknown neighbors. Outlier scores are not
recalculated after interpolation. Unknown flags alone do not reject an
epoch. An empty exclusion range disables outlier-based rejection.

Baselines are computed before analysis-bin selection and can therefore
use bins not returned in the output. Both baseline means are calculated
even when correction is disabled. Baseline means ignore missing values
but not flagged bins as such. If there are no usable baseline values,
the mean is NaN. Zero is valid for subtraction but invalid for division.

For standardization, the input x is value_BC_interpolated after masking
rejected epochs and selecting binrange_std. Pooled parameters are
computed from the means of x at each observed
subject/channel/condition/bin, then across those means within
subject/channel (equal weight per nonmissing mean, not per epoch). Epoch
parameters use x across epochs at the same subject/channel/bin, pooling
conditions. The intermediate condition/bin means are not returned. Both
methods ignore missing values when estimating parameters; non-finite
arithmetic can still propagate. No parameter columns are returned for
std_method = “none”.

Use value_clean_std for analysis. Use
epoch_contains_outlier_interpolated to identify outlier-rejected epochs;
use is.finite(value_clean_std) to identify usable analysis rows,
including failures from missing baselines or standardization. Rows
outside binrange_std and unobserved bins are not represented.

| `std_method`       | Final value for an unrejected row                   |
|--------------------|-----------------------------------------------------|
| `none`             | `x`                                                 |
| `scale by pooled`  | `x / value_mean_clean_SD`                           |
| `zscore by pooled` | `(x - value_mean_clean_MEAN) / value_mean_clean_SD` |
| `scale by epoch`   | `x / value_clean_SD`                                |
| `zscore by epoch`  | `(x - value_clean_MEAN) / value_clean_SD`           |

### Worked example: retained, repaired and rejected epochs

This intentionally small dataset demonstrates the logic rather than
recommending a threshold or baseline window. All rows belong to one
subject, condition and channel. Only the amplitude z-score can trigger a
TRUE flag in this example; the other thresholds are `Inf`. The first bin
still has unknown derivative scores. Baseline subtraction uses bin 4 and
standardization is disabled so that the corrected values are easy to
inspect. The missing baseline in epoch 4 intentionally generates a
warning.

![Selected rows of the worked example, showing raw amplitude, original
and post-interpolation flags, baseline correction and the final analysis
value.](reference/figures/output-example.png)

Selected rows of the worked example, showing raw amplitude, original and
post-interpolation flags, baseline correction and the final analysis
value.

- Epoch 1: no TRUE flags. The first bin has an unknown flag but remains
  usable; a normal bin is also retained.
- Epoch 2: the isolated outlier in bin 4 is replaced by the mean of bins
  3 and 5, changing the baseline from 30 to 3.2. The epoch is retained.
- Epoch 3: adjacent outliers cannot be repaired. Even a bin with a FALSE
  flag (bin 6) has a missing final value because the whole epoch is
  rejected.
- Epoch 4: no TRUE flags, but the missing baseline makes the final value
  non-finite. It is not counted as outlier-rejected.

Reproduce the example with:

``` r

# Construct four epochs with eight bins each ----
example_df <- data.frame(
  Subject = 1, condition = "A", channel = "corrugator",
  epoch_1based = rep(1:4, each = 8), bin_index_1based = rep(1:8, 4),
  rms_value = c(2, 3, 2, 3, 2, 3, 2, 3,
                2.2, 3.2, 2.4, 30, 4, 3.5, 2.3, 3.2,
                2.4, 3.1, 2.1, 30, 30, 3.2, 2.5, 3.3,
                2.1, 3.4, 2.2, NA, 2.4, 3.6, 2.2, 3.5))

# Use simplified thresholds to isolate the four scenarios.
# A missing comparison remains unknown even with an Inf threshold.
example_out <- process_emg(
  example_df, ivs = "condition", binrange_outlierdetection = 1:8,
  z_thresholds = c(1.4, Inf, Inf, Inf), binrange_baseline = 4,
  binrange_std = 1:8, std_method = "none", show_progress = FALSE)

# Inspect the key rows from the illustration ----
example_out |>
  dplyr::filter((epoch_1based == 1 & bin_index_1based %in% c(1, 5)) |
                (epoch_1based == 2 & bin_index_1based %in% c(4, 5)) |
                (epoch_1based == 3 & bin_index_1based %in% c(4, 6)) |
                (epoch_1based == 4 & bin_index_1based == 6)) |>
  dplyr::select(epoch_1based, bin_index_1based, dvvalue, is_outlier,
                value_interpolated, is_outlier_interpolated,
                epoch_contains_outlier_interpolated, BL, BL_interpolated,
                BC, value_BC_interpolated, value_clean_std)
```

The full result contains 32 rows; the illustration shows seven selected
rows. With `show_progress = TRUE`, epoch rejection is 25% (1/4) and
unusable analysis bins are 50% (16/32).

## Development

``` r

# From the package root
devtools::document()
devtools::check()
```

The regression tests in `tests/` are run by `R CMD check`.

## Custom column names

All three R functions accept column names as character strings. The
original identifier names remain the defaults. Preprocessing preserves
the supplied input column names; generated output columns retain their
documented names.

``` r

out <- process_emg(df_custom, ivs = "stimulus", dv = "amplitude",
                        subject_col = "participant", channel_col = "muscle",
                        epoch_col = "trial", bin_col = "time_bin")
plots <- plot_emg(out, condition = "stimulus", subject_col = "participant",
                  channel_col = "muscle", bin_col = "time_bin")
```

[`mark_emg_outliers()`](https://henkvs.github.io/fEMGprep/reference/mark_EMG_outliers.md)
accepts the same four identifier arguments and uses `value_col` for the
amplitude column. Its optional `filter` expression refers to the actual
input column names. Epoch IDs must be positive integers; bin indices may
be any finite integers, including zero and negative values. Plot
summaries retain their internal `subject`, `channel`, `bin`, and
`condition` naming conventions where applicable.
