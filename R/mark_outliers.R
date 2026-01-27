#' @importFrom dplyr filter mutate group_by ungroup arrange across summarize left_join select if_else
#' @importFrom purrr pmap_lgl
#' @importFrom rlang sym parse_expr
#' @importFrom glue glue
#' @importFrom stringr str_detect
#' @importFrom progress progress_bar
#' @importFrom stats sd mean scale
#' Mark outlier bins in facial EMG data using multi-step z-score rules
#'
#' Computes four z-score metrics (within-epoch value and derivative; across-epoch value
#' and derivative) and flags bins as outliers if any exceed the specified thresholds.
#' Refer to Berger, A., Mitschke, V., Dignath, D., Eder, A., & van Steenbergen, H. (2020). The face of control: Corrugator supercilii tracks aversive conflict signals in the service of adaptive cognitive control. Psychophysiology, 57, e13524.
#' Optionally applies a filtering expression prior to computing z-scores.
#'
#' @param df A data frame containing facial EMG data.
#' @param ivs Name of a grouping column (or columns) used as independent variables
#'   (conditions) used for grouping (e.g., c("RespError","Condition")).
#'   Can be a single column name (character). If you want multiple IVs, pass a character
#'   vector (e.g., c("RespError","Condition")).
#' @param value_col Name of the numeric column containing EMG values to evaluate
#'   (e.g., "rms_value").
#' @param z_thresholds Numeric vector of length 4 with thresholds for RMSz1..RMSz4.
#' @param diagnostic_mode Logical; reserved for future use.
#' @param filter Optional string with a dplyr filter expression evaluated on `df`
#'   before computing outliers (e.g., "bin_index_1based %in% c(3,4,5)").
#'
#' @details
#' Required columns in `df`:
#' \itemize{
#'   \item Subject
#'   \item channel
#'   \item epoch_1based
#'   \item bin_index_1based
#'   \item `value_col` (e.g., rms_value)
#' }
#'
#' @return `df` with added columns: RMSz1, RMSz2, RMSz3, RMSz4, is_outlier.
#'
#' @examples
#' # df2 <- mark_EMG_outliers(df, ivs = "RespError", value_col = "rms_value")
#'
#' @export

mark_EMG_outliers <- function(df, ivs = "condition", value_col = "rms_value",z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                              diagnostic_mode = FALSE, filter = NULL, show_progress = TRUE) {

  n_steps <- 5  # 4 major steps: filtering, RMSz1&2, RMSz3&4, marking outliers

  if (show_progress) {

    pb <- progress_bar$new(
      format = "[:bar] :current/:total (:percent) eta: :eta",
      total = n_steps,
      clear = FALSE,
      width = 60
    )


    pb$tick()  # 0: After init

  }

  # Evaluate filter expression if provided
  if (!is.null(filter)) {
    # be careful with this, can be buggy and corrupt you dataframe
    df_filtered <- df %>% filter(!!rlang::parse_expr(filter))

  } else {
    df_filtered <- df
  }


  if (show_progress) { pb$tick() }  # 1: After filtering

  # Compute RMSz1 and RMSz2: z-scores and derivative z-scores within epoch
  df_filtered <- df_filtered %>%
    group_by(Subject, channel, across(all_of(condition)), epoch_1based) %>%
    arrange(bin_index_1based, .by_group = TRUE) %>%
    mutate(
      RMSz1 = scale(!!sym(value_col))[, 1],
      deriv_rms = !!sym(value_col) - lag(!!sym(value_col)),
      RMSz2 = scale(deriv_rms)[, 1]
    ) %>%
    ungroup()

  if (show_progress) { pb$tick() } # 2: After RMSz1 and RMSz2

  # Compute RMSz3 and RMSz4: z-scores across epochs grouped by Subject
  df_filtered <- df_filtered %>%
    group_by(Subject, channel, across(all_of(condition)), bin_index_1based) %>%
    arrange(epoch_1based, .by_group = TRUE) %>%
    mutate(
      RMSz3 = scale(!!sym(value_col))[, 1],
      RMSz4 = scale(deriv_rms)[, 1]
    ) %>%
    ungroup()

  if (show_progress) { pb$tick() } # 3: After RMSz3 and RMSz4

  # Mark outliers
  df_filtered <- df_filtered %>%
    mutate(
      is_outlier = pmap_lgl(
        list(RMSz1, RMSz2, RMSz3, RMSz4), ~
          abs(..1) > z_thresholds[1] ||
          abs(..2) > z_thresholds[2] ||
          abs(..3) > z_thresholds[3] ||
          abs(..4) > z_thresholds[4]
      )
    )

  if (show_progress) { pb$tick() }   # 4: After marking outliers

  # Join with original df to return full data with new columns
  cols_to_remove <- intersect(names(df), c("RMSz1", "RMSz2", "RMSz3", "RMSz4", "is_outlier"))

  df <- df %>%
    select(-all_of(cols_to_remove)) %>%  # remove existing versions
    left_join(
      df_filtered %>%
        select(Subject, channel, all_of(condition), epoch_1based, bin_index_1based,
               RMSz1, RMSz2, RMSz3, RMSz4, is_outlier),
      by = c("Subject", "channel", condition, "epoch_1based", "bin_index_1based")
    )

  return(df)
}
