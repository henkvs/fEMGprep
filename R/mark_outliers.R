#' Mark outlier bins in facial EMG data using multi-step z-score rules
#'
#' Computes four z-score metrics (within-epoch value and derivative; across-epoch value
#' and derivative) and flags bins as outliers if any exceed the specified thresholds.
#' Refer to Berger, A., Mitschke, V., Dignath, D., Eder, A., & van Steenbergen, H. (2020).
#' The face of control: Corrugator supercilii tracks aversive conflict signals in the service
#' of adaptive cognitive control. Psychophysiology, 57, e13524.
#' Optionally applies a filtering expression prior to computing z-scores.
#'
#' @param df A data frame containing facial EMG data.
#' @param ivs Character vector of grouping column name(s) used as independent variables
#' (conditions) for grouping (e.g., c("RespError","Condition")). Can be a single column
#' name (character).
#' @param value_col Name of the numeric column containing EMG values to evaluate
#' (e.g., "rms_value").
#' @param z_thresholds Numeric vector of length 4 with thresholds for RMSz1..RMSz4.
#' @param diagnostic_mode Logical; reserved for future use.
#' @param filter Optional string with a dplyr filter expression evaluated on df
#' before computing outliers (e.g., "bin_index_1based `%in%` c(3,4,5)").
#' @param show_progress Logical; if TRUE, shows a progress bar (default TRUE).
#'
#' @details
#' Required columns in df:
#' \itemize{
#' \item Subject
#' \item channel
#' \item epoch_1based
#' \item bin_index_1based
#' \item value_col (e.g., rms_value)
#' }
#'
#' @return df with added columns: RMSz1, RMSz2, RMSz3, RMSz4, is_outlier.
#'
#' @examples
#' # df2 <- mark_EMG_outliers(df, ivs = "RespError", value_col = "rms_value")
#'
#' @export
mark_EMG_outliers <- function(df,
                              ivs = "condition",
                              value_col = "rms_value",
                              z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                              diagnostic_mode = FALSE,
                              filter = NULL,
                              show_progress = TRUE) {

  n_steps <- 5 # filtering, RMSz1&2, RMSz3&4, marking outliers (+ init)

  pb <- NULL
  if (isTRUE(show_progress)) {
    pb <- progress::progress_bar$new(
      format = "[:bar] :current/:total (:percent) eta: :eta",
      total = n_steps,
      clear = FALSE,
      width = 60
    )
    pb$tick() # 0: After init
  }


# Evaluate filter expression if provided ----------------------------------



  if (!is.null(filter)) {
    # be careful with this, can be buggy and corrupt your dataframe
    df_filtered <- df %>% dplyr::filter(!!rlang::parse_expr(filter))
  } else {
    df_filtered <- df
  }

  if (!is.null(pb)) pb$tick() # 1: After filtering


#  Compute RMSz1 and RMSz2: z-scores and derivative z-scores withi --------


  df_filtered <- df_filtered %>%
    dplyr::group_by(Subject, channel, dplyr::across(dplyr::all_of(ivs)), epoch_1based) %>%
    dplyr::arrange(bin_index_1based, .by_group = TRUE) %>%
    dplyr::mutate(
      RMSz1 = stats::scale(rlang::eval_tidy(rlang::sym(value_col)))[, 1],
      deriv_rms = rlang::eval_tidy(rlang::sym(value_col)) - dplyr::lag(rlang::eval_tidy(rlang::sym(value_col))),
      RMSz2 = stats::scale(deriv_rms)[, 1]
    ) %>%
    dplyr::ungroup()

  if (!is.null(pb)) pb$tick() # 2: After RMSz1 and RMSz2


#   Compute RMSz3 and RMSz4: z-scores across epochs grouped by Sub --------


  df_filtered <- df_filtered %>%
    dplyr::group_by(Subject, channel, dplyr::across(dplyr::all_of(ivs)), bin_index_1based) %>%
    dplyr::arrange(epoch_1based, .by_group = TRUE) %>%
    dplyr::mutate(
      RMSz3 = stats::scale(rlang::eval_tidy(rlang::sym(value_col)))[, 1],
      RMSz4 = stats::scale(deriv_rms)[, 1]
    ) %>%
    dplyr::ungroup()

  if (!is.null(pb)) pb$tick() # 3: After RMSz3 and RMSz4


#   Mark outliers ---------------------------------------------------------


  df_filtered <- df_filtered %>%
    dplyr::mutate(
      is_outlier = purrr::pmap_lgl(
        list(RMSz1, RMSz2, RMSz3, RMSz4),
        ~ abs(..1) > z_thresholds[1] ||
          abs(..2) > z_thresholds[2] ||
          abs(..3) > z_thresholds[3] ||
          abs(..4) > z_thresholds[4]
      )
    )

  if (!is.null(pb)) pb$tick() # 4: After marking outliers


#   Join with original df to return full data with new columns ------------


  cols_to_remove <- intersect(names(df), c("RMSz1", "RMSz2", "RMSz3", "RMSz4", "is_outlier"))

  df <- df %>%
    dplyr::select(-dplyr::all_of(cols_to_remove)) %>% # remove existing versions
    dplyr::left_join(
      df_filtered %>%
        dplyr::select(
          Subject, channel, dplyr::all_of(ivs), epoch_1based, bin_index_1based,
          RMSz1, RMSz2, RMSz3, RMSz4, is_outlier
        ),
      by = c("Subject", "channel", ivs, "epoch_1based", "bin_index_1based")
    )

  df
}
