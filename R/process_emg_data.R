#' @importFrom dplyr filter mutate group_by ungroup arrange across summarize left_join select if_else
#' @importFrom purrr pmap_lgl
#' @importFrom rlang sym parse_expr
#' @importFrom glue glue
#' @importFrom stringr str_detect
#' @importFrom progress progress_bar
#' @importFrom stats sd mean scale
#' Detect outliers, baseline-correct, and standardize facial EMG data
#'
#' Pipeline that flags outliers (via [mark_EMG_outliers()]), optionally interpolates
#' isolated outlier bins, performs baseline correction, and standardizes values using
#' pooled or epoch-based methods.
#'
#' @param df A data frame containing facial EMG data.
#' @param ivs Character vector of column names representing independent variables
#'   (conditions) used for grouping (e.g., c("RespError","Condition")).
#'   Can be a single column name (character). If you want multiple IVs, pass a character
#'   vector (e.g., c("RespError","Condition")).
#' @param dv Character scalar. Name of the dependent variable column to process.
#'   Common options include "rms_value" or "mav_value".
#' @param binrange_outlierdetection Integer vector of bins used for outlier detection.
#' @param interpolation_method Whether to interpolate isolated outlier bins.
#' @param binrange_excludeoutlier Integer vector of bins used to define whether an epoch
#'   is considered contaminated by outliers.
#' @param baseline_method Baseline correction method: "subtraction", "division", or "none".
#' @param binrange_baseline Integer vector of baseline bins.
#' @param std_method Standardization method:
#'   "none", "scale by pooled", "zscore by pooled", "scale by epoch", "zscore by epoch".
#' @param binrange_std Integer vector of bins included in standardization.
#'
#' @details
#' Required columns in `df`:
#' \itemize{
#'   \item Subject
#'   \item channel
#'   \item epoch_1based
#'   \item bin_index_1based
#'   \item `dv` column (e.g., rms_value)
#' }
#'
#' @return A data frame at the bin level containing processed values and flags
#' (including baseline corrected and standardized values depending on settings).
#'
#' @examples
#' # out <- process_emg_data(df, ivs = c("RespError"), dv = "rms_value")
#'
#' @export

# Function to detect EMG outliers, perform baseline correction, and standardize values
# returns a new dataframe with ...
# Version history:
# version 1.2 Henk van Steenbergen 25 Jun 2025
# 24 Jun 2025 completely rewritten by Jin Yan
# original outline Jun 2025 by Henk van Steenbergen
# Make sure df includes the following variables:
# Subject: subject's ID
# channel: fEMG channel
# epoch_1based: Index of epoch / trial
# bin_index_1based: Index of bin in each epoch / trial

process_EMG_data <- function(df, ivs,
                             dv = c("rms_value","mav_value"), # Dependent variable to process
                             binrange_outlierdetection = c(3:20), # The bins  that should be included for outlier detection
                             interpolation_method = c("isolated bins","none"), # Whether to interpolate isolated outlier bins
                             binrange_excludeoutlier = binrange_outlierdetection,
                             baseline_method = c("subtraction","division","none"), # baseline correction method(s)
                             binrange_baseline = c(3), # Baseline bins
                             std_method = c("scale by pooled","none","zsore by pooled","scale by epoch","zscore by epoch"), # Standardization method
                             binrange_std = c(4:13), # Bins to include in standardization)
                             diagnostic_mode = FALSE,
                             show_progress = TRUE)
{

  dv <- match.arg(dv)
  interpolation_method <- match.arg(interpolation_method)
  baseline_method <- match.arg(baseline_method)
  std_method <- match.arg(std_method)

  df_filtered <- df


  # Filter expression for outlier detection
  #filter_outliers <- glue::glue("bin_index_1based %in% {binrange_outlierdetection} ") |> as.character()
  filter_outliers <- glue::glue("bin_index_1based %in% c({paste(binrange_outlierdetection, collapse = ',')})") |>
    as.character()

  #Bin index in the plot
  #df_filtered$bin_plot = df_filtered$bin_index_1based- min(binrange_baseline)

  #initialize result lists
  df_filtered_bin_all <- list()
  df_avg_bin_all <- list()
  df_filtered_sum_all <- list()

  # Here is the smart stuff: marks outliers
  df_filtered <- mark_EMG_outliers(df_filtered,ivs = ivs,value_col = dv,filter = filter_outliers,diagnostic_mode = diagnostic_mode, show_progress = show_progress)

  # show one Subject data, first 100 epochs
  # ggplot(
  #   data = filter(df, Subject == "428", epoch_1based %in% c(1:100)),
  #   aes(x = bin_index_1based, y = rms_value, group = RespError, color = RespError)
  # ) +
  #   geom_line() +
  #   geom_point(aes(color = is_outlier)) +
  #   scale_color_manual(values = c("TRUE" = "red", "FALSE" = "black")) +
  #   facet_wrap(~channel,nrow = 2) +
  #   facet_trelliscope(Subject ~ epoch_1based)

  #let's interpolate bin values that are isolated
  df_filtered <- df_filtered %>%
    group_by(Subject, channel, across(all_of(ivs)),epoch_1based) %>%
    arrange(bin_index_1based, .by_group = TRUE) %>%
    mutate(
      interpolation_method = interpolation_method,
      dvvalue = !!sym(dv),
      prev_outlier = lag(is_outlier),
      next_outlier = lead(is_outlier),
      prev_value = lag(!!sym(dv)),
      next_value = lead(!!sym(dv)),
      value_interpolated = case_when(
        interpolation_method == "isolated bins" & is_outlier == TRUE & prev_outlier == FALSE & next_outlier == FALSE ~ (prev_value + next_value) / 2,
        TRUE ~ !!sym(dv)  # otherwise keep the original
      ),
      is_outlier_interpolated = case_when(
        interpolation_method == "isolated bins" & is_outlier == TRUE & prev_outlier == FALSE & next_outlier == FALSE ~ FALSE, #bin that can be interpolated will not regard as an outlier
        TRUE ~ is_outlier  # otherwise keep the original
      )
    ) %>%
    ungroup()


  # Flag epochs containing any outliers and also do baseline correction
  df_filtered <- df_filtered %>%
    group_by(Subject,channel,epoch_1based) %>%
    mutate(epoch_contains_outlier = any(if_else(bin_index_1based %in% binrange_excludeoutlier,is_outlier,NA), na.rm = TRUE)) %>%
    mutate(BL = mean(if_else(bin_index_1based %in% binrange_baseline, !!sym(dv),NA_real_),na.rm = TRUE),
           BC = if (baseline_method == "subtraction") {
             !!sym(dv) - BL
           } else if (baseline_method == "division"){
             !!sym(dv) / BL
           } else if (baseline_method == "none"){
             !!sym(dv)
           }) %>%
    mutate(epoch_contains_outlier_interpolated = any(if_else(bin_index_1based %in% binrange_excludeoutlier,is_outlier_interpolated,NA), na.rm = TRUE)) %>% #only outliers that cannot be interpolated
    mutate(BL_interpolated = mean(if_else(bin_index_1based  %in% binrange_baseline, value_interpolated,NA_real_),na.rm = TRUE),
           value_BC_interpolated = if (baseline_method == "subtraction") {
             value_interpolated - BL_interpolated
           } else if (baseline_method == "division"){
             value_interpolated / BL_interpolated
           } else if (baseline_method == "none"){
             value_interpolated
           },
           baseline_method = baseline_method)

  # Summarize data: how many epochs had outliers (with/without interpolation)
  df_filtered_sum <- df_filtered %>%
    select(Subject, channel, epoch_1based, all_of(ivs), epoch_contains_outlier,epoch_contains_outlier_interpolated) %>%
    distinct() %>%
    group_by(Subject,channel,across(all_of(ivs))) %>%
    summarize(n = n(),n_withoutliers = sum(epoch_contains_outlier, na.rm = TRUE),n_withoutliers_interpolated = sum(epoch_contains_outlier_interpolated, na.rm = TRUE),
              baseline_method = baseline_method,
              dv = dv) %>%
    ungroup()

  # Standardization, only containing clean data
  if(!str_detect(std_method,"epoch")){
    df_avg_bin <- df_filtered %>%
      filter(bin_index_1based %in% binrange_std) %>%
      group_by(Subject,channel,bin_index_1based,across(all_of(ivs))) %>%
      #  summarize(rms_mean_clean = mean(if_else(epoch_contains_outlier == FALSE,rms_BC,NA),na.rm = TRUE))
      summarize(value_mean_clean = mean(if_else(epoch_contains_outlier_interpolated == FALSE,value_BC_interpolated,NA),na.rm = TRUE)) %>%
      ungroup()

    if (std_method=="none"){
      #no standardization
      df_avg_bin <- df_avg_bin %>%
        mutate(value_mean_clean_std = value_mean_clean,
               dv = dv,
               std_method = std_method)
    }else if (str_detect(std_method,"pooled")){
      #classical: pooled
      df_avg_bin <- df_avg_bin %>%
        group_by(Subject,channel) %>%
        mutate(value_mean_clean_MEAN = mean(value_mean_clean,na.rm = TRUE),
               value_mean_clean_SD = sd(value_mean_clean,na.rm = TRUE),
               value_mean_clean_std = if (str_detect(std_method,"scale")) {
                 value_mean_clean/sd(value_mean_clean,na.rm = TRUE)}
               else if(str_detect(std_method,"zscore")){
                 (value_mean_clean - value_mean_clean_MEAN)/value_mean_clean_SD
               }) %>%
        mutate(dv = dv,std_method = std_method) %>%
        ungroup()
    }

    # Trial-level standardization
    if (std_method=="none"){
      df_filtered_bin <- df_filtered %>%
        filter(bin_index_1based %in% binrange_std) %>%
        mutate(value_clean_std = ifelse(epoch_contains_outlier_interpolated == FALSE,value_BC_interpolated,NA)) %>%
        mutate(dv = dv,std_method = std_method)
    }else if (str_detect(std_method,"pooled")){
      df_filtered_bin <- df_filtered %>%
        filter(bin_index_1based %in% binrange_std) %>%
        left_join(df_avg_bin %>% select(Subject,channel,value_mean_clean_SD,value_mean_clean_MEAN) %>% distinct(),by = c("Subject","channel"))

      df_filtered_bin <- df_filtered_bin %>%
        mutate(value_clean_std = if (str_detect(std_method,"scale")) {
          ifelse(epoch_contains_outlier_interpolated == FALSE,value_BC_interpolated/value_mean_clean_SD,NA)}
          else if(str_detect(std_method,"zscore")){
            ifelse(epoch_contains_outlier_interpolated == FALSE,(value_BC_interpolated - value_mean_clean_MEAN)/value_mean_clean_SD,NA)
          }) %>%
        mutate(dv = dv,std_method = std_method)
    }
  }else if (str_detect(std_method,"epoch")){
    # Std by epoch
    df_filtered_bin <- df_filtered %>%
      filter(bin_index_1based %in% binrange_std) %>%
      group_by(Subject,channel, bin_index_1based) %>%
      mutate(value_clean_SD = sd(if_else(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated,NA_real_),na.rm = TRUE),
             value_clean_MEAN = mean(if_else(epoch_contains_outlier_interpolated == FALSE, value_BC_interpolated,NA_real_),na.rm = TRUE)) %>%
      ungroup() %>%
      mutate(value_clean_std = if (str_detect(std_method,"scale")) {
        ifelse(epoch_contains_outlier_interpolated == FALSE,value_BC_interpolated/value_clean_SD,NA)}
        else if(str_detect(std_method,"zscore")){
          ifelse(epoch_contains_outlier_interpolated == FALSE,(value_BC_interpolated - value_clean_MEAN)/value_clean_SD,NA)
        }) %>%
      mutate(dv = dv,std_method = std_method)

    df_avg_bin <- df_filtered_bin %>%
      group_by(Subject,channel,bin_index_1based,across(all_of(ivs))) %>%
      summarize(value_mean_clean_std = mean(value_clean_std,na.rm = TRUE)) %>%
      ungroup() %>%
      mutate(dv = dv,std_method = std_method)

  }



  # Save results
  key <- paste(dv, baseline_method, sep = "__")
  df_filtered_bin_all[[key]] <- df_filtered_bin
  df_avg_bin_all[[key]] <- df_avg_bin
  df_filtered_sum_all[[key]] <- df_filtered_sum


  # Merge nested lists into final data frames
  df_filtered_bin_all <- bind_rows(df_filtered_bin_all)
  df_avg_bin_all <- bind_rows(df_avg_bin_all)
  df_filtered_sum_all <- bind_rows(df_filtered_sum_all)

  # return(list(
  #   df_filtered_sum = df_filtered_sum_all,
  #   df_avg_bin = df_avg_bin_all,
  #   df_filtered_bin = df_filtered_bin_all
  # ))
  #
  return(df_filtered_bin_all)

}
