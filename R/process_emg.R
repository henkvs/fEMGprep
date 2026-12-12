#' Preprocess facial EMG data
#'
#' Detect outliers, optionally interpolate isolated outlier bins, flag contaminated
#' epochs, apply baseline correction, and standardize clean EMG values.
#'
#' @inheritParams mark_emg_outliers
#' @param subject_col Character string naming the subject column (default `Subject`).
#' @param channel_col Character string naming the channel column (default `channel`).
#' @param epoch_col Character string naming the epoch column (default `epoch_1based`).
#' @param bin_col Character string naming the bin column (default `bin_index_1based`).
#' @param dv Name of any numeric EMG column to process (default `"rms_value"`).
#' @param binrange_outlierdetection Finite integer bins used to compute z-scores (including zero and negative bins).
#' @param interpolation_method `"isolated bins"` (default) replaces an outlier
#'   flanked by two non-outlier rows in the same epoch with their mean;
#'   `"none"` leaves values and flags unchanged.
#' @param binrange_excludeoutlier Bins used to flag contaminated epochs. Defaults
#'   to the detection range. An empty numeric vector disables epoch exclusion.
#' @param baseline_method `"subtraction"` (default), `"division"`, or `"none"`.
#' @param binrange_baseline Bins used to estimate each epoch's baseline mean.
#'   May be empty when baseline correction is disabled.
#' @param std_method `"scale by pooled"` (default), `"zscore by pooled"`,
#'   `"scale by epoch"`, `"zscore by epoch"`, or `"none"`.
#' @param binrange_std Bins retained in the output and used for standardization.
#'
#' @param binsize Optional positive bin duration in milliseconds.
#' @param bin1_start Optional start time of bin 1 in milliseconds.
#' @param bin_display Bin overview mode: `"auto"`, `"matrix"`, `"compressed"`, or `"none"`.
#'
#' @details
#' With `show_progress = TRUE`, a bin overview shows observed bins and selected ranges.
#' Timing metadata is informational; exact intervals use bin starts and exclusive ends.
#' Inconsistent detection, baseline and standardization ranges warn without changing
#' the requested ranges. The overview is suppressed by `bin_display = "none"`.
#'
#' Outlier detection is performed before interpolation and baseline correction.
#' Interpolation uses neighboring rows ordered by bin index, even if indices
#' are not consecutive. Missing outlier flags are not treated as FALSE for
#' interpolation. An epoch is contaminated if any flag is TRUE in the exclusion
#' range; unknown flags alone do not trigger exclusion.
#'
#' Baselines are estimated within subject, channel and epoch separately for
#' original and interpolated values, ignoring missing EMG values. Contaminated
#' epochs remain in the output but their `value_clean_std` is set to NA.
#' For pooled standardization, clean epochs are averaged by subject, channel,
#' condition and bin. The mean and sample SD of these averages are then computed
#' within subject and channel. For epoch-based standardization, the mean and
#' sample SD are computed across clean epochs at each subject/channel/bin,
#' pooling conditions. Scaling divides by SD; z-scoring also subtracts the mean.
#' Missing baselines, zero baselines for division, and undefined or zero SDs
#' produce warnings; arithmetic results (including NaN/Inf) are not silently replaced.
#' With `show_progress = TRUE`, exclusion percentages are reported for input
#' epochs rejected after interpolation and for observed analysis bins with
#' non-finite final values. Both reports include the overall percentage and
#' the unweighted mean and range across observed subject/channel/condition
#' combinations (all columns in `ivs`). Bins outside `binrange_std` and absent
#' rows are not counted as unusable analysis bins.
#'
#' @return An ungrouped tibble with one row per input bin in `binrange_std`,
#'   sorted by subject, channel, condition, epoch and bin. In addition to input
#'   columns, it contains `dvvalue`, the four z-scores, `is_outlier`, neighboring values
#'   and flags, `value_interpolated`, `is_outlier_interpolated`,
#'   `epoch_contains_outlier`, `epoch_contains_outlier_interpolated`, `BL`,
#'   `BL_interpolated`, `BC`, `value_BC_interpolated`, `value_clean_std`, and
#'   method labels (`dv`, `interpolation_method`, `baseline_method`, `std_method`).
#'   Pooled methods add `value_mean_clean_MEAN` and `value_mean_clean_SD`;
#'   epoch methods add `value_clean_MEAN` and `value_clean_SD`.
#' @seealso [mark_emg_outliers()]
#' @export
#' @examples
#' df <- expand.grid(Subject = 1, channel = "corrugator", epoch_1based = 1:6,
#'                   bin_index_1based = 1:20, condition = "A")
#' df$rms_value <- sqrt(seq_len(nrow(df)))
#' out <- process_emg(df, ivs = "condition", show_progress = FALSE)
process_emg <- function(df, ivs, dv = "rms_value",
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
                             bin_display = c("auto", "matrix", "compressed", "none")) {
  # Validate input ----
  check_string(dv, "dv")
  interpolation_method <- match.arg(interpolation_method)
  baseline_method <- match.arg(baseline_method)
  std_method <- match.arg(std_method)
  validate_emg_data(df, ivs, dv, subject_col, channel_col, epoch_col, bin_col)
  validate_outlier_args(z_thresholds, diagnostic_mode, show_progress)
  check_bins(binrange_outlierdetection, "binrange_outlierdetection")
  check_bins(binrange_excludeoutlier, "binrange_excludeoutlier", allow_empty = TRUE)
  check_bins(binrange_baseline, "binrange_baseline", allow_empty = baseline_method == "none")
  check_bins(binrange_std, "binrange_std")

  bins <- df[[bin_col]]
  bin_display <- match.arg(bin_display)
  if (!is.null(binsize) && (!is.numeric(binsize) || length(binsize) != 1L ||
      !is.finite(binsize) || binsize <= 0)) stop("binsize must be a positive finite number.", call. = FALSE)
  if (!is.null(bin1_start) && (!is.numeric(bin1_start) || length(bin1_start) != 1L ||
      !is.finite(bin1_start))) stop("bin1_start must be a finite number.", call. = FALSE)
  if (is.null(binsize) && !is.null(bin1_start)) warning("binsize is needed to display time ranges.", call. = FALSE)
  emg_check_subset(binrange_outlierdetection, bins, "binrange_outlierdetection", "available bins")
  emg_check_subset(binrange_baseline, binrange_outlierdetection, "binrange_baseline", "binrange_outlierdetection")
  emg_check_subset(binrange_std, binrange_outlierdetection, "binrange_std", "binrange_outlierdetection")
  if (show_progress && bin_display != "none") {
    ranges <- list(binrange_outlierdetection = binrange_outlierdetection,
                   binrange_excludeoutlier = binrange_excludeoutlier,
                   binrange_baseline = binrange_baseline, binrange_std = binrange_std)
    message(emg_bin_overview(bins, ranges, binsize, bin1_start, bin_display))
  }
  check_bin_coverage(bins, binrange_std, "binrange_std", required = TRUE)
  check_bin_coverage(bins, binrange_excludeoutlier, "binrange_excludeoutlier")
  if (baseline_method != "none") check_bin_coverage(bins, binrange_baseline, "binrange_baseline")
  if (length(setdiff(intersect(binrange_excludeoutlier, bins), binrange_outlierdetection))) {
    warning("Some exclusion bins are outside the detection range and have unknown outlier flags.",
            call. = FALSE)
  }

  grp_subject <- c(subject_col, channel_col)
  grp_epoch <- c(grp_subject, epoch_col)
  grp_exclusion <- c(grp_subject, ivs)
  grp_interp <- c(grp_subject, ivs, epoch_col)
  grp_bin <- c(grp_subject, bin_col)
  grp_avg <- c(grp_bin, ivs)
  data <- tibble::as_tibble(df)
  # Clear stale method-specific statistics when reprocessing earlier output.
  old_stats <- c("value_mean_clean_MEAN", "value_mean_clean_SD", "value_clean_MEAN", "value_clean_SD")
  data <- dplyr::select(data, -dplyr::any_of(old_stats))
  n_epochs <- nrow(unique(data[grp_epoch]))
  report_emg(show_progress, "Preprocessing ", nrow(data), " bins in ", n_epochs, " epochs (", dv, ").")

  # Detect outliers ----
  report_emg(show_progress, "[1/5] Detecting outliers.")
  filter_outliers <- sprintf(".data[[%s]] %%in%% c(%s)", encodeString(bin_col, quote = '"'),
                             paste(binrange_outlierdetection, collapse = ","))
  data <- mark_emg_outliers(data, ivs = ivs, value_col = dv, z_thresholds = z_thresholds,
                            filter = filter_outliers, diagnostic_mode = diagnostic_mode,
                            show_progress = show_progress, subject_col = subject_col,
                            channel_col = channel_col, epoch_col = epoch_col, bin_col = bin_col)

  # Interpolate isolated outlier bins ----
  report_emg(show_progress, "[2/5] Interpolation: ", interpolation_method, ".")
  data <- data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(grp_interp))) |>
    dplyr::arrange(.data[[bin_col]], .by_group = TRUE) |>
    dplyr::mutate(
      dvvalue = .data[[dv]], interpolation_method = .env$interpolation_method,
      prev_outlier = dplyr::lag(.data$is_outlier), next_outlier = dplyr::lead(.data$is_outlier),
      prev_value = dplyr::lag(.data$dvvalue), next_value = dplyr::lead(.data$dvvalue),
      value_interpolated = dplyr::if_else(
        .env$interpolation_method == "isolated bins" & .data$is_outlier &
          !.data$prev_outlier & !.data$next_outlier,
        (.data$prev_value + .data$next_value) / 2, as.numeric(.data$dvvalue),
        missing = as.numeric(.data$dvvalue)),
      is_outlier_interpolated = dplyr::if_else(
        .env$interpolation_method == "isolated bins" & .data$is_outlier &
          !.data$prev_outlier & !.data$next_outlier,
        FALSE, .data$is_outlier, missing = .data$is_outlier)) |>
    dplyr::ungroup()
  report_emg(show_progress, "  Interpolated bins: ",
             sum(data$is_outlier & !data$is_outlier_interpolated, na.rm = TRUE), ".")

  # Flag contaminated epochs and calculate baselines ----
  report_emg(show_progress, "[3/5] Flagging contaminated epochs; baseline: ", baseline_method, ".")
  data <- data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(grp_epoch))) |>
    dplyr::mutate(
      epoch_contains_outlier = any(.data$is_outlier[.data[[bin_col]] %in%
                                                      .env$binrange_excludeoutlier], na.rm = TRUE),
      epoch_contains_outlier_interpolated = any(.data$is_outlier_interpolated[
        .data[[bin_col]] %in% .env$binrange_excludeoutlier], na.rm = TRUE),
      BL = mean(.data$dvvalue[.data[[bin_col]] %in% .env$binrange_baseline], na.rm = TRUE),
      BL_interpolated = mean(.data$value_interpolated[.data[[bin_col]] %in%
                                                        .env$binrange_baseline], na.rm = TRUE),
      BC = correct_baseline(.data$dvvalue, .data$BL, .env$baseline_method),
      value_BC_interpolated = correct_baseline(.data$value_interpolated, .data$BL_interpolated,
                                               .env$baseline_method),
      baseline_method = .env$baseline_method) |>
    dplyr::ungroup()
  epochs <- unique(data[c(grp_epoch, ivs, "epoch_contains_outlier", "epoch_contains_outlier_interpolated",
                          "BL", "BL_interpolated")])
  report_emg(show_progress, "  Contaminated epochs before/after interpolation: ",
             sum(epochs$epoch_contains_outlier), "/", sum(epochs$epoch_contains_outlier_interpolated),
             " of ", n_epochs, ".")
  if (show_progress) {
    report_exclusion(epochs, grp_exclusion, epochs$epoch_contains_outlier_interpolated,
                     "Input epochs excluded after interpolation")
  }
  if (baseline_method != "none") {
    invalid <- !is.finite(epochs$BL) | !is.finite(epochs$BL_interpolated)
    if (baseline_method == "division") invalid <- invalid | epochs$BL == 0 | epochs$BL_interpolated == 0
    if (any(invalid)) warning(sum(invalid), " epoch(s) have an invalid baseline for ",
                              baseline_method, ".", call. = FALSE)
  }

  # Select analysis bins and mask contaminated epochs ----
  report_emg(show_progress, "[4/5] Selecting analysis bins and masking contaminated epochs.")
  data <- data |>
    dplyr::filter(.data[[bin_col]] %in% .env$binrange_std) |>
    dplyr::mutate(value_clean_std = dplyr::if_else(.data$epoch_contains_outlier_interpolated,
                                                   NA_real_, as.numeric(.data$value_BC_interpolated)))
  report_emg(show_progress, "  Retained bins: ", nrow(data), "; bins from contaminated epochs: ",
             sum(data$epoch_contains_outlier_interpolated), ".")

  # Standardize clean values ----
  report_emg(show_progress, "[5/5] Standardization: ", std_method, ".")
  if (std_method %in% c("scale by pooled", "zscore by pooled")) {
    # Equal weight for each observed condition/bin mean, regardless of epoch count.
    params <- data |>
      dplyr::group_by(dplyr::across(dplyr::all_of(grp_avg))) |>
      dplyr::summarise(value_mean_clean = mean(.data$value_clean_std, na.rm = TRUE), .groups = "drop") |>
      dplyr::group_by(dplyr::across(dplyr::all_of(grp_subject))) |>
      dplyr::summarise(value_mean_clean_MEAN = mean(.data$value_mean_clean, na.rm = TRUE),
                       value_mean_clean_SD = stats::sd(.data$value_mean_clean, na.rm = TRUE),
                       .groups = "drop")
    warn_invalid_sd(params$value_mean_clean_SD, "subject/channel")
    data <- data |>
      dplyr::left_join(params, by = grp_subject) |>
      dplyr::mutate(value_clean_std = standardize_emg(.data$value_clean_std,
                                                      .data$value_mean_clean_MEAN, .data$value_mean_clean_SD, .env$std_method))
  } else if (std_method %in% c("scale by epoch", "zscore by epoch")) {
    # Across epochs at each time bin, not across bins within each epoch.
    data <- data |>
      dplyr::group_by(dplyr::across(dplyr::all_of(grp_bin))) |>
      dplyr::mutate(value_clean_SD = stats::sd(.data$value_clean_std, na.rm = TRUE),
                    value_clean_MEAN = mean(.data$value_clean_std, na.rm = TRUE),
                    value_clean_std = standardize_emg(.data$value_clean_std,
                                                      .data$value_clean_MEAN, .data$value_clean_SD, .env$std_method)) |>
      dplyr::ungroup()
    params <- unique(data[c(grp_bin, "value_clean_SD")])
    warn_invalid_sd(params$value_clean_SD, "subject/channel/bin")
  }
  # Keep rejected values NA even when the scaling parameters are undefined.
  data <- dplyr::mutate(data,
                        value_clean_std = dplyr::if_else(.data$epoch_contains_outlier_interpolated, NA_real_,
                                                         .data$value_clean_std),
                        dv = .env$dv, std_method = .env$std_method)
  report_emg(show_progress, "Finished: ", nrow(data), " rows; ",
             sum(is.finite(data$value_clean_std)), " finite clean values.")
  if (show_progress) {
    report_exclusion(data, grp_exclusion, !is.finite(data$value_clean_std),
                     "Unusable analysis bins")
  }
  data
}

# Helpers for preprocessing ----
check_bin_coverage <- function(available, requested, arg, required = FALSE) {
  if (!length(requested)) return(invisible(NULL))
  missing <- setdiff(requested, available)
  if (required && !length(intersect(available, requested))) {
    stop(arg, " does not select any observed bins.", call. = FALSE)
  }
  if (length(missing)) warning(arg, " contains bins not present in the data: ",
                               paste(missing, collapse = ", "), call. = FALSE)
  invisible(NULL)
}

correct_baseline <- function(value, baseline, method) {
  switch(method, subtraction = value - baseline, division = value / baseline, none = value)
}

standardize_emg <- function(value, center, sd, method) {
  if (startsWith(method, "zscore")) (value - center) / sd else value / sd
}

warn_invalid_sd <- function(sd, grouping) {
  invalid <- !is.finite(sd) | sd == 0
  if (any(invalid)) warning(sum(invalid), " ", grouping,
                            " group(s) have an undefined or zero standard deviation.", call. = FALSE)
}

# Summarize exclusion without weighting groups by their number of epochs or bins.
exclusion_percentages <- function(data, groups, excluded) {
  grouped <- dplyr::group_by(data, dplyr::across(dplyr::all_of(groups)), .drop = TRUE)
  group_pct <- vapply(dplyr::group_rows(grouped), function(i) 100 * mean(excluded[i]),
                      numeric(1))
  c(overall = 100 * mean(excluded), mean = mean(group_pct),
    min = min(group_pct), max = max(group_pct))
}

report_exclusion <- function(data, groups, excluded, label) {
  pct <- exclusion_percentages(data, groups, excluded)
  message(sprintf(paste0("  %s:\n",
                         "    Overall: %.1f%% (%d/%d)\n",
                         "    Mean across groups: %.1f%%\n",
                         "    Range across groups: %.1f%% to %.1f%%"),
                  label, pct[["overall"]], sum(excluded), length(excluded),
                  pct[["mean"]], pct[["min"]], pct[["max"]]))
}
