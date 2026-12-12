# Plot facial EMG time courses and within-subject differences

Summarizes processed EMG data per participant, condition, channel and
time bin, then plots participant-weighted means and standard errors.
Optionally computes all pairwise within-subject condition differences
before averaging.

## Usage

``` r
plot_emg(
  data, condition = "condition", dv = "value_clean_std",
  within_subject = FALSE, min_epochs = 15, baseline_bins = NULL,
  show_individual = FALSE, condition_order = NULL,
  scales = c("free_y", "fixed", "free_x", "free"),
  error = c("se", "ci", "none")
,
  subject_col = "Subject", channel_col = "channel", bin_col = "bin_index_1based")
```

## Arguments

- subject_col:

  Character string naming the subject column (default `Subject`).

- channel_col:

  Character string naming the channel column (default `channel`).

- bin_col:

  Character string naming the bin column (default `bin_index_1based`).

- data:

  A data frame returned by
  [`process_emg()`](https://henkvs.github.io/fEMGprep/reference/process_emg.md),
  with columns `Subject`, `channel`, `bin_index_1based`, and the
  specified condition and value columns. Bin indices may be any finite
  integers, including zero and negative values. Each row should
  represent one epoch within a group.

- condition:

  Character string naming the condition column.

- dv:

  Character string naming the processed EMG value column.

- within_subject:

  Logical; calculate paired condition differences?

- min_epochs:

  Minimum number of finite epoch values required for a participant-level
  mean within each condition, channel and bin.

- baseline_bins:

  Optional vector of finite integer baseline bins to shade (including
  zero and negative bins). Supply the bins used for baseline correction;
  the default is no shading.

- show_individual:

  Logical; overlay individual participant trajectories?

- condition_order:

  Optional character vector specifying the order of all observed
  conditions. Defaults to factor levels (if a factor) or first
  appearance in `data`. Contrasts are calculated as later minus earlier
  conditions.

- scales:

  Facet scales: `"free_y"` (default), `"fixed"`, `"free_x"`, or
  `"free"`.

- error:

  Uncertainty ribbon: `"se"` (mean +/- 1 SEM), `"ci"` (pointwise 95
  percent t confidence interval), or `"none"`.

## Value

A named list with `conditions` (a ggplot object) and `differences` (a
ggplot object or `NULL` when not requested or no valid pairs exist).
Each plot's `data` contains the plotted summary, including `n_subjects`,
`value` (mean), `se`, `lower` and `upper`. In the difference plot the
`condition` column contains contrast labels.

## Details

Non-finite values do not count toward `min_epochs`. Successfully
interpolated finite values do count. Participants are weighted equally,
irrespective of their number of retained epochs. A difference requires
both condition means to meet the threshold in the same participant,
channel and bin. Sample sizes may vary across bins and contrasts.

Ribbons around condition means are ordinary between-participant
uncertainty intervals, not within-subject corrected intervals.
Difference ribbons are computed from paired differences. Intervals are
pointwise, not simultaneous, and are omitted when fewer than two
participants contribute. Missing bins within the observed bin range are
retained as missing values so that trajectories do not connect across
them.

## Examples

``` r
if (FALSE) { # \dontrun{
plots <- plot_emg(df3, "condition", within_subject = TRUE,
                  min_epochs = 15, baseline_bins = 4)
plots$conditions
plots$differences
} # }
```
