# Mark outlier bins in facial EMG data

Computes four z-scores and flags a bin when any absolute z-score exceeds
its corresponding threshold.

## Usage

``` r
mark_emg_outliers(df, ivs = "condition", value_col = "rms_value",
                              z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                              diagnostic_mode = FALSE, filter = NULL,
                              show_progress = TRUE,
  subject_col = "Subject", channel_col = "channel",
                             epoch_col = "epoch_1based", bin_col = "bin_index_1based")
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

- value_col:

  Name of the numeric EMG column, e.g. `"rms_value"`. Missing values are
  allowed; infinite values are not.

- z_thresholds:

  Four nonnegative numeric thresholds, in order RMSz1 to RMSz4. Use
  `Inf` to prevent a metric from flagging an outlier.

- diagnostic_mode:

  Logical scalar, reserved for future use; currently has no effect.

- filter:

  Optional character scalar containing a dplyr filter expression, e.g.
  `"bin_index_1based %in% 3:20"`. Only matching rows enter the
  calculations.

- show_progress:

  Logical scalar; report processing stages and counts with messages when
  `TRUE`.

## Value

The input data frame in its original row order, with numeric columns
`RMSz1`, `RMSz2`, `RMSz3`, `RMSz4` and logical `is_outlier`. Existing
columns with these names are replaced. The input is not modified by
reference.

## Details

RMSz1 and RMSz2 standardize the EMG value and its first difference
within subject, channel, condition and epoch. Differences are calculated
between successive selected rows ordered by bin index, not divided by
elapsed time. RMSz3 and RMSz4 standardize those same quantities across
epochs, within subject, channel, condition and bin. All four use the
sample standard deviation. The first selected bin has no derivative.
Missing or undefined z-scores are retained; a flag is TRUE if any
available metric exceeds its threshold, FALSE if all four comparisons
are FALSE, and NA otherwise. Rows excluded by the filter receive NA for
all five output columns.

## References

Berger, A., Mitschke, V., Dignath, D., Eder, A., & van Steenbergen, H.
(2020). The face of control: Corrugator supercilii tracks aversive
conflict signals in the service of adaptive cognitive control.
Psychophysiology, 57, e13524.

## See also

[`process_emg()`](https://henkvs.github.io/fEMGprep/reference/process_emg.md)

## Examples

``` r
df <- expand.grid(Subject = 1, channel = "corrugator", epoch_1based = 1:4,
                  bin_index_1based = 1:5, condition = "A")
df$rms_value <- sqrt(seq_len(nrow(df)))
mark_emg_outliers(df, show_progress = FALSE)
#>    Subject    channel epoch_1based bin_index_1based condition rms_value
#> 1        1 corrugator            1                1         A  1.000000
#> 2        1 corrugator            2                1         A  1.414214
#> 3        1 corrugator            3                1         A  1.732051
#> 4        1 corrugator            4                1         A  2.000000
#> 5        1 corrugator            1                2         A  2.236068
#> 6        1 corrugator            2                2         A  2.449490
#> 7        1 corrugator            3                2         A  2.645751
#> 8        1 corrugator            4                2         A  2.828427
#> 9        1 corrugator            1                3         A  3.000000
#> 10       1 corrugator            2                3         A  3.162278
#> 11       1 corrugator            3                3         A  3.316625
#> 12       1 corrugator            4                3         A  3.464102
#> 13       1 corrugator            1                4         A  3.605551
#> 14       1 corrugator            2                4         A  3.741657
#> 15       1 corrugator            3                4         A  3.872983
#> 16       1 corrugator            4                4         A  4.000000
#> 17       1 corrugator            1                5         A  4.123106
#> 18       1 corrugator            2                5         A  4.242641
#> 19       1 corrugator            3                5         A  4.358899
#> 20       1 corrugator            4                5         A  4.472136
#>         RMSz1       RMSz2      RMSz3      RMSz4 is_outlier
#> 1  -1.4642639          NA -1.2465270         NA         NA
#> 2  -1.4290532          NA -0.2842441         NA         NA
#> 3  -1.4064281          NA  0.4541416         NA         NA
#> 4  -1.3900560          NA  1.0766295         NA         NA
#> 5  -0.4547908  1.42194434 -1.1920432  1.3159152      FALSE
#> 6  -0.4973078  1.39288223 -0.3548060  0.1804406      FALSE
#> 7  -0.5221422  1.37049399  0.4151130 -0.5070681      FALSE
#> 8  -0.5388977  1.35237492  1.1317362 -0.9892878      FALSE
#> 9   0.1690979 -0.05260755 -1.1804214  1.2322272      FALSE
#> 10  0.1441992  0.02411302 -0.3678861  0.3070108      FALSE
#> 11  0.1271340  0.07552158  0.4049405 -0.4512374      FALSE
#> 12  0.1142190  0.11339045  1.1433670 -1.0880006      FALSE
#> 13  0.6636401 -0.54725455 -1.1752818  1.2087215      FALSE
#> 14  0.6656392 -0.54212472 -0.3734489  0.3361596      FALSE
#> 15  0.6655818 -0.53517513  0.4002230 -0.4313685      FALSE
#> 16  0.6648219 -0.52795511  1.1485078 -1.1135126      FALSE
#> 17  1.0863168 -0.82208224 -1.1723778  1.1971487      FALSE
#> 18  1.1165227 -0.87487052 -0.3765319  0.3496258      FALSE
#> 19  1.1358544 -0.91084044  0.3974976 -0.4210088      FALSE
#> 20  1.1499128 -0.93781026  1.1514121 -1.1257657      FALSE
```
