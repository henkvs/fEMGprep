<!-- README.md is generated from README.Rmd. Please edit that file -->

# fEMGprep

Preprocess binned facial electromyography (fEMG) data: detect outliers,
interpolate isolated outlier bins, flag contaminated epochs, baseline-correct,
and standardize clean values.

## Installation

```r
# install.packages("pak")
pak::pak("henkvs/fEMGprep")
```

To install a local development copy, run `devtools::install()` from the package root.

## Input and example

Provide one row per subject, channel, epoch and bin. Required identifiers are
`Subject`, `channel`, `epoch_1based` and `bin_index_1based`. Epoch IDs must be
unique across conditions within each subject/channel; condition values must
be constant within an epoch. Specify condition columns with `ivs` (or use
`character(0)` to pool conditions). EMG values must be numeric; missing values
are permitted.

```r
library(fEMGprep)
set.seed(42)
df <- expand.grid(Subject = 1:2, channel = "corrugator", epoch_1based = 1:12,
                  bin_index_1based = 1:20)
df$condition <- ifelse(df$epoch_1based <= 6, "A", "B")
df$rms_value <- runif(nrow(df), 1, 5)

out <- process_emg_data(df, ivs = "condition", dv = "rms_value",
                        binrange_outlierdetection = 3:20, binrange_baseline = 3,
                        binrange_std = 4:13, std_method = "scale by pooled")
head(out)
```

`mark_EMG_outliers()` can also be used independently to obtain the four
z-scores and outlier flags without baseline correction or standardization.

## Processing decisions

- Outlier detection uses value and derivative z-scores within and across epochs.
  Bins outside the detection range have unknown flags (`NA`). Unknown flags alone
  do not cause epoch exclusion.
- Isolated flagged bins can be interpolated using their two neighboring
  non-outlier rows; contaminated epochs are identified after interpolation.
- Baseline correction is applied within each epoch, separately for the original
  and interpolated values.
- Pooled standardization uses the distribution of condition/bin means within
  subject/channel. Epoch-based standardization uses the distribution across
  epochs at each subject/channel/bin, pooling conditions.
- The output retains only `binrange_std`. Contaminated epochs remain present,
  but their `value_clean_std` is missing. Zero or undefined standard deviations
  and invalid baselines produce warnings rather than silently changing the formulas.

Use `show_progress = FALSE` to suppress processing messages. Warnings and errors
remain visible. See `?process_emg_data` and `?mark_EMG_outliers` for details.

## Development

```r
# From the package root
devtools::document()
devtools::check()
```

The regression tests in `tests/` are run by `R CMD check`.
