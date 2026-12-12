#' Mark outlier bins in facial EMG data
#'
#' Computes four z-scores and flags a bin when any absolute z-score exceeds
#' its corresponding threshold.
#'
#' @param subject_col Character string naming the subject column (default `Subject`).
#' @param channel_col Character string naming the channel column (default `channel`).
#' @param epoch_col Character string naming the epoch column (default `epoch_1based`).
#' @param bin_col Character string naming the bin column (default `bin_index_1based`).
#' @param df A nonempty data frame with `Subject`, `channel`, `epoch_1based`,
#'   `bin_index_1based`, the condition columns in `ivs`, and a numeric EMG column.
#'   Epoch IDs must be positive integers; bin indices may be any finite integers,
#'   including zero and negative values. Within each subject and
#'   channel, an epoch must belong to one condition combination and each bin
#'   must occur at most once. Grouping identifiers must not be missing.
#' @param ivs Character vector of condition column names. Use `character(0)`
#'   to pool across conditions.
#' @param value_col Name of the numeric EMG column, e.g. `"rms_value"`.
#'   Missing values are allowed; infinite values are not.
#' @param z_thresholds Four nonnegative numeric thresholds, in order RMSz1 to
#'   RMSz4. Use `Inf` to prevent a metric from flagging an outlier.
#' @param diagnostic_mode Logical scalar, reserved for future use; currently
#'   has no effect.
#' @param filter Optional character scalar containing a dplyr filter expression,
#'   e.g. `"bin_index_1based %in% 3:20"`. Only matching rows enter the calculations.
#' @param show_progress Logical scalar; report processing stages and counts
#'   with messages when `TRUE`.
#'
#' @details
#' RMSz1 and RMSz2 standardize the EMG value and its first difference within
#' subject, channel, condition and epoch. Differences are calculated between
#' successive selected rows ordered by bin index, not divided by elapsed time.
#' RMSz3 and RMSz4 standardize those same quantities across epochs, within
#' subject, channel, condition and bin. All four use the sample standard deviation.
#' The first selected bin has no derivative. Missing or undefined z-scores
#' are retained; a flag is TRUE if any available metric exceeds its threshold,
#' FALSE if all four comparisons are FALSE, and NA otherwise. Rows excluded
#' by the filter receive NA for all five output columns.
#'
#' @return The input data frame in its original row order, with numeric columns
#'   `RMSz1`, `RMSz2`, `RMSz3`, `RMSz4` and logical `is_outlier`. Existing columns
#'   with these names are replaced. The input is not modified by reference.
#' @references Berger, A., Mitschke, V., Dignath, D., Eder, A., & van Steenbergen,
#'   H. (2020). The face of control: Corrugator supercilii tracks aversive conflict
#'   signals in the service of adaptive cognitive control. Psychophysiology, 57, e13524.
#' @seealso [process_emg()]
#' @import data.table
#' @importFrom rlang .data .env
#' @export
#' @examples
#' df <- expand.grid(Subject = 1, channel = "corrugator", epoch_1based = 1:4,
#'                   bin_index_1based = 1:5, condition = "A")
#' df$rms_value <- sqrt(seq_len(nrow(df)))
#' mark_emg_outliers(df, show_progress = FALSE)
mark_emg_outliers <- function(df, ivs = "condition", value_col = "rms_value",
                              z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                              diagnostic_mode = FALSE, filter = NULL,
                              show_progress = TRUE,
                             subject_col = "Subject", channel_col = "channel",
                             epoch_col = "epoch_1based", bin_col = "bin_index_1based") {
  # Validate input ----
  validate_emg_data(df, ivs, value_col, subject_col, channel_col, epoch_col, bin_col)
  validate_outlier_args(z_thresholds, diagnostic_mode, show_progress)
  out_cols <- c("RMSz1", "RMSz2", "RMSz3", "RMSz4", "is_outlier")
  grp_epoch <- c(subject_col, channel_col, ivs, epoch_col)
  grp_bin <- c(subject_col, channel_col, ivs, bin_col)
  keys <- c(grp_epoch, bin_col)

  # Select rows without losing their original positions ----
  if (!is.null(filter)) {
    check_string(filter, "filter")
    filter_df <- as.data.frame(df)
    row_col <- ".emg_row_id"
    while (row_col %in% names(filter_df)) row_col <- paste0(row_col, "_")
    filter_df[[row_col]] <- seq_len(nrow(df))
    idx <- dplyr::filter(filter_df, !!rlang::parse_expr(filter))[[row_col]]
  } else {
    idx <- seq_len(nrow(df))
  }
  report_emg(show_progress, "  Outlier detection: ", length(idx), " of ", nrow(df), " bins selected.")
  if (!length(idx)) warning("No rows selected for outlier detection.", call. = FALSE)

  # A separate working table avoids modifying the caller's data by reference.
  DT <- data.table::as.data.table(as.data.frame(df)[idx, keys, drop = FALSE])
  if (length(idx)) DT[, `:=`(.row_id = idx, .value = as.numeric(df[[value_col]][idx]))]

  # Within-epoch z-scores ----
  if (nrow(DT)) {
    report_emg(show_progress, "  Computing within-epoch value and derivative z-scores.")
    data.table::setorderv(DT, c(grp_epoch, bin_col), na.last = TRUE)
    DT[, c("RMSz1", "deriv_rms", "RMSz2") := {
      d <- .value - data.table::shift(.value)
      list(emg_zscore(.value), d, emg_zscore(d))
    }, by = grp_epoch]

    # Across-epoch z-scores ----
    report_emg(show_progress, "  Computing across-epoch value and derivative z-scores.")
    DT[, `:=`(RMSz3 = emg_zscore(.value), RMSz4 = emg_zscore(deriv_rms)), by = grp_bin]

    # A TRUE comparison takes precedence over missing comparisons.
    DT[, is_outlier := abs(RMSz1) > z_thresholds[1] | abs(RMSz2) > z_thresholds[2] |
         abs(RMSz3) > z_thresholds[3] | abs(RMSz4) > z_thresholds[4]]
  }

  # Restore original rows, including those outside the filter ----
  out <- if (data.table::is.data.table(df)) data.table::copy(df) else df
  for (col in out_cols) {
    x <- if (col == "is_outlier") rep(NA, nrow(df)) else rep(NA_real_, nrow(df))
    if (length(idx)) x[DT$.row_id] <- DT[[col]]
    out[[col]] <- x
  }
  report_emg(show_progress, "  Flagged bins: ", sum(out$is_outlier, na.rm = TRUE),
             "; selected bins with unknown status: ", sum(is.na(out$is_outlier[idx])), ".")
  out
}

# Equivalent to base::scale() with sample SD; undefined scores remain missing.
emg_zscore <- function(x) {
  x <- x - mean(x, na.rm = TRUE)
  n <- sum(!is.na(x))
  x / sqrt(sum(x^2, na.rm = TRUE) / max(1, n - 1L))
}

# Shared validation and reporting ----
check_string <- function(x, arg) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop(arg, " must be a nonempty character scalar.", call. = FALSE)
  }
}

check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(arg, " must be TRUE or FALSE.", call. = FALSE)
  }
}

check_bins <- function(x, arg, allow_empty = FALSE) {
  if (!is.numeric(x) || !is.null(dim(x)) || (!allow_empty && !length(x)) || any(!is.finite(x)) ||
      any(x != floor(x))) {
    stop(arg, " must contain finite integer bin indices",
         if (allow_empty) " (or be an empty numeric vector)." else ".", call. = FALSE)
  }
}

check_epoch_ids <- function(x, arg) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)) ||
      any(x < 1 | x != floor(x))) {
    stop(arg, " must contain positive integer epoch IDs.", call. = FALSE)
  }
}

# These columns are generated by the pipeline and cannot serve as identifiers.
emg_output_cols <- function() {
  c("RMSz1", "RMSz2", "RMSz3", "RMSz4", "is_outlier", "dvvalue", "interpolation_method",
    "prev_outlier", "next_outlier", "prev_value", "next_value", "value_interpolated",
    "is_outlier_interpolated", "epoch_contains_outlier", "epoch_contains_outlier_interpolated",
    "BL", "BL_interpolated", "BC", "value_BC_interpolated", "baseline_method",
    "value_clean_std", "value_mean_clean_MEAN", "value_mean_clean_SD", "value_clean_MEAN",
    "value_clean_SD", "value_mean_clean", "dv", "std_method", "in_baseline", "in_exclude", ".row_id", ".value",
    "deriv_rms", "z_thresholds", "grp_epoch", "grp_bin", "keys", "idx")
}

validate_emg_data <- function(df, ivs, value_col, subject_col = "Subject",
                              channel_col = "channel", epoch_col = "epoch_1based",
                              bin_col = "bin_index_1based") {
  if (!is.data.frame(df) || !nrow(df)) stop("df must be a nonempty data frame.", call. = FALSE)
  if (anyNA(names(df)) || any(!nzchar(names(df))) || anyDuplicated(names(df))) {
    stop("df must have unique, nonempty column names.", call. = FALSE)
  }
  check_string(value_col, "EMG value column")
  id_cols <- c(subject_col, channel_col, epoch_col, bin_col)
  for (arg in list(subject_col, channel_col, epoch_col, bin_col)) check_string(arg, "Identifier column")
  if (anyDuplicated(id_cols) || any(id_cols %in% emg_output_cols())) {
    stop("Identifier columns must be distinct and not reserved output names.", call. = FALSE)
  }
  if (!is.character(ivs) || anyNA(ivs) || any(!nzchar(ivs)) || anyDuplicated(ivs)) {
    stop("ivs must be a character vector of unique column names.", call. = FALSE)
  }
  conflicts <- intersect(c(ivs, value_col), c(id_cols, emg_output_cols()))
  if (length(conflicts) || value_col %in% ivs) {
    stop("Condition and EMG columns must be distinct from identifiers and generated/reserved columns: ",
         paste(unique(c(conflicts, intersect(value_col, ivs))), collapse = ", "), call. = FALSE)
  }
  required <- c(id_cols, ivs, value_col)
  missing <- setdiff(required, names(df))
  if (length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
  data <- as.data.frame(df)
  identifiers <- data[c(id_cols, ivs)]
  invalid <- names(identifiers)[!vapply(identifiers, function(x) is.atomic(x) && is.null(dim(x)) &&
                                        !anyNA(x), logical(1))]
  if (length(invalid)) stop("Invalid or missing grouping identifiers in: ",
                            paste(invalid, collapse = ", "), call. = FALSE)
  check_epoch_ids(data[[epoch_col]], epoch_col)
  check_bins(data[[bin_col]], bin_col)
  value <- data[[value_col]]
  if (!is.numeric(value) || !is.null(dim(value)) || any(is.infinite(value))) {
    stop("The EMG column '", value_col, "' must be numeric without infinite values.", call. = FALSE)
  }

  # Baseline correction assumes conditions do not vary within an epoch.
  epoch_cols <- c(subject_col, channel_col, epoch_col)
  epoch_conditions <- unique(data[c(epoch_cols, ivs)])
  if (anyDuplicated(epoch_conditions[epoch_cols])) {
    stop("An epoch belongs to multiple condition combinations within a subject/channel. ",
         "Use a unique epoch identifier across conditions.", call. = FALSE)
  }
  if (anyDuplicated(data[id_cols])) {
    stop("Duplicate Subject/channel/epoch/bin combinations detected.", call. = FALSE)
  }
  invisible(NULL)
}

validate_outlier_args <- function(z_thresholds, diagnostic_mode, show_progress) {
  if (!is.numeric(z_thresholds) || !is.null(dim(z_thresholds)) || length(z_thresholds) != 4L || anyNA(z_thresholds) ||
      any(z_thresholds < 0)) {
    stop("z_thresholds must contain four nonnegative numeric thresholds.", call. = FALSE)
  }
  check_flag(diagnostic_mode, "diagnostic_mode")
  check_flag(show_progress, "show_progress")
}

report_emg <- function(show_progress, ...) {
  if (show_progress) message(...)
}
