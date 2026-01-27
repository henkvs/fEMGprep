#' Detect outliers, baseline-correct, and standardize facial EMG data
#'
#' Pipeline that flags outliers (via [_outliers()]), optionally interpolates
#' isolated outlier bins, performs baseline correction, and standardizes values using
#' pooled or epoch-based methods.
#'
#' @param df A data frame containing facial EMG data. Required columns: Subject,channel,epoch_1based,bin_index_1based, any dv column(s) (e.g., "rms_value")
#' @param ivs Character vector of column names representing independent variables
#' (conditions) used for grouping (e.g., c("RespError","Condition")). Can be a single
#' column name (character).
#' @param dv Character scalar. Name of the dependent variable column to process.
#' Common options include "rms_value" or "mav_value".
#' @param binrange_outlierdetection Integer vector of bins used for outlier detection.
#' @param z_thresholds Numeric vector of length 4 with thresholds for RMSz1..RMSz4.
#' @param interpolation_method Whether to interpolate isolated outlier bins.
#' @param binrange_excludeoutlier Integer vector of bins used to define whether an epoch
#' is considered contaminated by outliers.
#' @param baseline_method Baseline correction method: "subtraction", "division", or "none".
#' @param binrange_baseline Integer vector of baseline bins.
#' @param std_method Standardization method:
#' "none", "scale by pooled", "zscore by pooled", "scale by epoch", "zscore by epoch".
#' @param binrange_std Integer vector of bins included in standardization.
#' @param diagnostic_mode Logical; reserved for future use.
#' @param show_progress Logical; if TRUE, shows a progress bar in the outlier step (default TRUE).
#'
#' @return A data frame at the bin level containing processed values and flags
#' (including baseline corrected and standardized values depending on settings).
#'
#' @examples
#' # out <- process_emg_data(df, ivs = c("RespError"), dv = "rms_value")
#'
#' @export
process_emg_data <- function(df, ivs,
                             dv = c("rms_value", "mav_value"),
                             binrange_outlierdetection = c(3:20),
                             z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                             interpolation_method = c("isolated bins", "none"),
                             binrange_excludeoutlier = binrange_outlierdetection,
                             baseline_method = c("subtraction", "division", "none"),
                             binrange_baseline = c(3),
                             std_method = c("scale by pooled", "none", "zscore by pooled",
                                            "scale by epoch", "zscore by epoch"),
                             binrange_std = c(4:13),
                             diagnostic_mode = FALSE,
                             show_progress = TRUE) {

  dv <- match.arg(dv)
  interpolation_method <- match.arg(interpolation_method)
  baseline_method <- match.arg(baseline_method)
  std_method <- match.arg(std_method)

  df_filtered <- df


  n_steps <- 7

  pb2 <- NULL
  if (isTRUE(show_progress)) {
    pb2 <- progress::progress_bar$new(
      format = "[:bar] :current/:total (:percent) eta: :eta",
      total = n_steps,
      clear = FALSE,
      width = 60
    )
    pb2$tick() # 0: After init
  }

  # TODO: check if all cols exists
  # TODO: check if epoch not nested in condition and unique


#   Filter expression for outlier detection -------------------------------


  filter_outliers <- glue::glue(
    "bin_index_1based %in% c({paste(binrange_outlierdetection, collapse = ',')})"
  ) |>
    as.character()


#   Mark outliers ---------------------------------------------------------


  df_filtered <- mark_EMG_outliers(
    df_filtered,
    ivs = ivs,
    value_col = dv,
    z_thresholds = z_thresholds,
    filter = filter_outliers,
    diagnostic_mode = diagnostic_mode,
    show_progress = show_progress
  )

  if (!is.null(pb2)) pb2$tick() # 1: After outliers are marked with its own pb2

#   Interpolate isolated outlier bins (optional) --------------------------


  df_filtered <- df_filtered %>%
    dplyr::group_by(Subject, channel, dplyr::across(dplyr::all_of(ivs)), epoch_1based) %>%
    dplyr::arrange(bin_index_1based, .by_group = TRUE) %>%
    dplyr::mutate(
      interpolation_method = interpolation_method,
      dvvalue = rlang::eval_tidy(rlang::sym(dv)),
      prev_outlier = dplyr::lag(is_outlier),
      next_outlier = dplyr::lead(is_outlier),
      prev_value = dplyr::lag(rlang::eval_tidy(rlang::sym(dv))),
      next_value = dplyr::lead(rlang::eval_tidy(rlang::sym(dv))),
      value_interpolated = dplyr::case_when(
        interpolation_method == "isolated bins" &
          is_outlier == TRUE &
          prev_outlier == FALSE &
          next_outlier == FALSE ~ (prev_value + next_value) / 2,
        TRUE ~ rlang::eval_tidy(rlang::sym(dv))
      ),
      is_outlier_interpolated = dplyr::case_when(
        interpolation_method == "isolated bins" &
          is_outlier == TRUE &
          prev_outlier == FALSE &
          next_outlier == FALSE ~ FALSE,
        TRUE ~ is_outlier
      )
    ) %>%
    dplyr::ungroup()


  if (!is.null(pb2)) pb2$tick() # 2

#   Flag epochs containing outliers + baseline correction -----------------


  df_filtered <- df_filtered %>%
    dplyr::group_by(Subject, channel, epoch_1based) %>%
    dplyr::mutate(
      epoch_contains_outlier = any(
        dplyr::if_else(bin_index_1based %in% binrange_excludeoutlier, is_outlier, NA),
        na.rm = TRUE
      ),
      BL = mean(
        dplyr::if_else(bin_index_1based %in% binrange_baseline, rlang::eval_tidy(rlang::sym(dv)), NA_real_),
        na.rm = TRUE
      ),
      BC = if (baseline_method == "subtraction") {
        rlang::eval_tidy(rlang::sym(dv)) - BL
      } else if (baseline_method == "division") {
        rlang::eval_tidy(rlang::sym(dv)) / BL
      } else {
        rlang::eval_tidy(rlang::sym(dv))
      },
      epoch_contains_outlier_interpolated = any(
        dplyr::if_else(
          bin_index_1based %in% binrange_excludeoutlier,
          is_outlier_interpolated,
          NA
        ),
        na.rm = TRUE
      ),
      BL_interpolated = mean(
        dplyr::if_else(bin_index_1based %in% binrange_baseline, value_interpolated, NA_real_),
        na.rm = TRUE
      ),
      value_BC_interpolated = if (baseline_method == "subtraction") {
        value_interpolated - BL_interpolated
      } else if (baseline_method == "division") {
        value_interpolated / BL_interpolated
      } else {
        value_interpolated
      },
      baseline_method = baseline_method
    ) %>%
    dplyr::ungroup()

  if (!is.null(pb2)) pb2$tick() # 3

#   Summarize: how many epochs had outliers (with/without interpol --------


  df_filtered_sum <- df_filtered %>%
    dplyr::select(
      Subject, channel, epoch_1based, dplyr::all_of(ivs),
      epoch_contains_outlier, epoch_contains_outlier_interpolated
    ) %>%
    dplyr::distinct() %>%
    dplyr::group_by(Subject, channel, dplyr::across(dplyr::all_of(ivs))) %>%
    dplyr::summarize(
      n = dplyr::n(),
      n_withoutliers = sum(epoch_contains_outlier, na.rm = TRUE),
      n_withoutliers_interpolated = sum(epoch_contains_outlier_interpolated, na.rm = TRUE),
      baseline_method = baseline_method,
      dv = dv,
      .groups = "drop"
    )

  if (!is.null(pb2)) pb2$tick() # 4

#   Standardization (only containing clean data) --------------------------


  if (!stringr::str_detect(std_method, "epoch")) {

    df_avg_bin <- df_filtered %>%
      dplyr::filter(bin_index_1based %in% binrange_std) %>%
      dplyr::group_by(Subject, channel, bin_index_1based, dplyr::across(dplyr::all_of(ivs))) %>%
      dplyr::summarize(
        value_mean_clean = mean(
          dplyr::if_else(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_),
          na.rm = TRUE
        ),
        .groups = "drop"
      )

    if (std_method == "none") {

      df_avg_bin <- df_avg_bin %>%
        dplyr::mutate(
          value_mean_clean_std = value_mean_clean,
          dv = dv,
          std_method = std_method
        )

    } else if (stringr::str_detect(std_method, "pooled")) {

      df_avg_bin <- df_avg_bin %>%
        dplyr::group_by(Subject, channel) %>%
        dplyr::mutate(
          value_mean_clean_MEAN = mean(value_mean_clean, na.rm = TRUE),
          value_mean_clean_SD = stats::sd(value_mean_clean, na.rm = TRUE),
          value_mean_clean_std = if (stringr::str_detect(std_method, "scale")) {
            value_mean_clean / stats::sd(value_mean_clean, na.rm = TRUE)
          } else if (stringr::str_detect(std_method, "zscore")) {
            (value_mean_clean - value_mean_clean_MEAN) / value_mean_clean_SD
          } else {
            value_mean_clean
          }
        ) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(dv = dv, std_method = std_method)

    }

    # Trial-level standardization
    if (std_method == "none") {

      df_filtered_bin <- df_filtered %>%
        dplyr::filter(bin_index_1based %in% binrange_std) %>%
        dplyr::mutate(
          value_clean_std = ifelse(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_),
          dv = dv,
          std_method = std_method
        )

    } else if (stringr::str_detect(std_method, "pooled")) {

      df_filtered_bin <- df_filtered %>%
        dplyr::filter(bin_index_1based %in% binrange_std) %>%
        dplyr::left_join(
          df_avg_bin %>%
            dplyr::select(Subject, channel, value_mean_clean_SD, value_mean_clean_MEAN) %>%
            dplyr::distinct(),
          by = c("Subject", "channel")
        ) %>%
        dplyr::mutate(
          value_clean_std = if (stringr::str_detect(std_method, "scale")) {
            ifelse(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated / value_mean_clean_SD, NA_real_)
          } else if (stringr::str_detect(std_method, "zscore")) {
            ifelse(
              epoch_contains_outlier_interpolated == FALSE,
              (value_BC_interpolated - value_mean_clean_MEAN) / value_mean_clean_SD,
              NA_real_
            )
          } else {
            ifelse(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_)
          },
          dv = dv,
          std_method = std_method
        )

    } else {

      # Fallback: no change
      df_filtered_bin <- df_filtered %>%
        dplyr::filter(bin_index_1based %in% binrange_std) %>%
        dplyr::mutate(value_clean_std = ifelse(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_),
                      dv = dv, std_method = std_method)

    }




  } else {

    # Standardize by epoch
    df_filtered_bin <- df_filtered %>%
      dplyr::filter(bin_index_1based %in% binrange_std) %>%
      dplyr::group_by(Subject, channel, bin_index_1based) %>%
      dplyr::mutate(
        value_clean_SD = stats::sd(
          dplyr::if_else(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_),
          na.rm = TRUE
        ),
        value_clean_MEAN = mean(
          dplyr::if_else(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_),
          na.rm = TRUE
        )
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        value_clean_std = if (stringr::str_detect(std_method, "scale")) {
          ifelse(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated / value_clean_SD, NA_real_)
        } else if (stringr::str_detect(std_method, "zscore")) {
          ifelse(epoch_contains_outlier_interpolated == FALSE, (value_BC_interpolated - value_clean_MEAN) / value_clean_SD, NA_real_)
        } else {
          ifelse(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated, NA_real_)
        },
        dv = dv,
        std_method = std_method
      )

    df_avg_bin <- df_filtered_bin %>%
      dplyr::group_by(Subject, channel, bin_index_1based, dplyr::across(dplyr::all_of(ivs))) %>%
      dplyr::summarize(
        value_mean_clean_std = mean(value_clean_std, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(dv = dv, std_method = std_method)


  }
  if (!is.null(pb2)) pb2$tick() # 5

#   Save results (currently only dv + baseline_method are used as  --------


  key <- paste(dv, baseline_method, sep = "__")
  df_filtered_bin_all <- list()
  df_avg_bin_all <- list()
  df_filtered_sum_all <- list()

  df_filtered_bin_all[[key]] <- df_filtered_bin
  df_avg_bin_all[[key]] <- df_avg_bin
  df_filtered_sum_all[[key]] <- df_filtered_sum


#   Merge nested lists into final data frames -----------------------------

  if (!is.null(pb2)) pb2$tick() # 6

  df_filtered_bin_all <- dplyr::bind_rows(df_filtered_bin_all)
  df_avg_bin_all <- dplyr::bind_rows(df_avg_bin_all)
  df_filtered_sum_all <- dplyr::bind_rows(df_filtered_sum_all)


#   Return bin-level output (consistent with your original functio --------



  df_filtered_bin_all


}
