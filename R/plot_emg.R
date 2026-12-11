#' Plot facial EMG time courses and within-subject differences
#'
#' Summarizes processed EMG data per participant, condition, channel and time
#' bin, then plots participant-weighted means and standard errors. Optionally
#' computes all pairwise within-subject condition differences before averaging.
#'
#' @param subject_col Character string naming the subject column (default `Subject`).
#' @param channel_col Character string naming the channel column (default `channel`).
#' @param bin_col Character string naming the bin column (default `bin_index_1based`).
#' @param data A data frame returned by `process_emg_data()`, with columns
#'   `Subject`, `channel`, `bin_index_1based`, and the specified condition and
#'   value columns. Each row should represent one epoch within a group.
#' @param condition Character string naming the condition column.
#' @param dv Character string naming the processed EMG value column.
#' @param within_subject Logical; calculate paired condition differences?
#' @param min_epochs Minimum number of finite epoch values required for a
#'   participant-level mean within each condition, channel and bin.
#' @param baseline_bins Optional numeric vector of baseline bins to shade.
#'   Supply the bins used for baseline correction; the default is no shading.
#' @param show_individual Logical; overlay individual participant trajectories?
#' @param condition_order Optional character vector specifying the order of all
#'   observed conditions. Defaults to factor levels (if a factor) or first
#'   appearance in `data`. Contrasts are calculated as later minus earlier
#'   conditions.
#' @param scales Facet scales: `"free_y"` (default), `"fixed"`, `"free_x"`, or
#'   `"free"`.
#' @param error Uncertainty ribbon: `"se"` (mean +/- 1 SEM), `"ci"` (pointwise
#'   95 percent t confidence interval), or `"none"`.
#'
#' @return A named list with `conditions` (a ggplot object) and `differences`
#'   (a ggplot object or `NULL` when not requested or no valid pairs exist).
#'   Each plot's `data` contains the plotted summary, including `n_subjects`,
#'   `value` (mean), `se`, `lower` and `upper`. In the difference plot the
#'   `condition` column contains contrast labels.
#' @details Non-finite values do not count toward `min_epochs`. Successfully
#'   interpolated finite values do count. Participants are weighted equally,
#'   irrespective of their number of retained epochs. A difference requires
#'   both condition means to meet the threshold in the same participant,
#'   channel and bin. Sample sizes may vary across bins and contrasts.
#'   Ribbons around condition means are ordinary between-participant
#'   uncertainty intervals, not within-subject corrected intervals. Difference
#'   ribbons are computed from paired differences. Intervals are pointwise,
#'   not simultaneous, and are omitted when fewer than two participants
#'   contribute. Missing bins within the observed bin range are retained as
#'   missing values so that trajectories do not connect across them.
#' @examples
#' \dontrun{
#' plots <- plot_emg(df3, "condition", within_subject = TRUE,
#'                   min_epochs = 15, baseline_bins = 4)
#' plots$conditions
#' plots$differences
#' }
#' @importFrom rlang .data
#' @export
plot_emg <- function(data, condition = "condition", dv = "value_clean_std",
                     within_subject = FALSE, min_epochs = 15, baseline_bins = NULL,
                     show_individual = FALSE, condition_order = NULL,
                     scales = c("free_y", "fixed", "free_x", "free"),
                     error = c("se", "ci", "none"),
                             subject_col = "Subject", channel_col = "channel", bin_col = "bin_index_1based") {
  scales <- match.arg(scales)
  error <- match.arg(error)
  if (!is.data.frame(data) || nrow(data) == 0L) stop("`data` must be a non-empty data frame.")
  for (arg in list(condition = condition, dv = dv, subject_col = subject_col,
                   channel_col = channel_col, bin_col = bin_col)) {
    if (!is.character(arg) || length(arg) != 1L || is.na(arg) || !nzchar(arg)) {
      stop("Column arguments must be single column names.")
    }
  }
  required <- c(subject_col, channel_col, bin_col, condition, dv)
  if (anyDuplicated(required)) stop("Column arguments must name distinct columns.")
  if (!all(required %in% names(data))) {
    stop("Missing columns: ", paste(setdiff(required, names(data)), collapse = ", "))
  }
  if (!is.numeric(data[[dv]])) stop("`dv` must name a numeric column.")
  bins <- data[[bin_col]]
  if (!is.numeric(bins) || any(!is.finite(bins) | bins < 1 | bins != floor(bins))) {
    stop("`", bin_col, "` must contain positive integer bin indices.")
  }
  if (anyNA(data[c(subject_col, channel_col, condition)])) {
    stop("Participant, channel and condition identifiers cannot be missing.")
  }
  if (!is.numeric(min_epochs) || length(min_epochs) != 1L || !is.finite(min_epochs) ||
      min_epochs < 1 || min_epochs != floor(min_epochs)) {
    stop("`min_epochs` must be a positive integer.")
  }
  for (arg in list(within_subject = within_subject, show_individual = show_individual)) {
    if (!is.logical(arg) || length(arg) != 1L || is.na(arg)) {
      stop("`within_subject` and `show_individual` must be TRUE or FALSE.")
    }
  }
  if (!is.null(baseline_bins) && (!is.numeric(baseline_bins) ||
      any(!is.finite(baseline_bins) | baseline_bins < 1 | baseline_bins != floor(baseline_bins)))) {
    stop("`baseline_bins` must contain positive integer bin indices.")
  }

  # Preserve factor order or use the order of appearance.
  observed <- unique(as.character(data[[condition]]))
  if (is.null(condition_order)) {
    condition_order <- if (is.factor(data[[condition]])) {
      intersect(levels(data[[condition]]), observed)
    } else observed
  }
  if (!is.character(condition_order) || anyNA(condition_order) ||
      anyDuplicated(condition_order) || !setequal(condition_order, observed)) {
    stop("`condition_order` must contain each observed condition exactly once.")
  }
  bins <- seq(min(bins), max(bins))

  # Aggregate finite epoch values and retain groups below the threshold as NA.
  individual <- data.frame(subject = data[[subject_col]], channel = data[[channel_col]],
                           bin = data[[bin_col]],
                           condition = factor(data[[condition]], levels = condition_order),
                           value = data[[dv]])
  individual <- dplyr::group_by(individual, .data$subject, .data$channel,
                                .data$bin, .data$condition)
  individual <- dplyr::summarise(individual, value = if (sum(is.finite(.data$value)) >= min_epochs) {
    mean(.data$value[is.finite(.data$value)])
  } else NA_real_, .groups = "drop")
  individual <- .emg_complete_bins(individual, bins)
  if (!any(is.finite(individual$value))) {
    stop("No participant-level means meet `min_epochs`.")
  }

  p_conditions <- .emg_timecourse(individual, baseline_bins, show_individual, scales,
                                  error, "EMG response", "Condition time courses")
  p_differences <- NULL
  if (within_subject) {
    differences <- .emg_pairwise(individual, condition_order)
    if (!is.null(differences)) {
      p_differences <- .emg_timecourse(differences, baseline_bins, show_individual,
                                      scales, error, "EMG difference", "Within-subject differences")
    }
  }
  list(conditions = p_conditions, differences = p_differences)
}

# Complete bins within observed participant/channel/condition combinations.
.emg_complete_bins <- function(dat, bins) {
  keys <- c("subject", "channel", "condition")
  grid <- merge(unique(dat[keys]), data.frame(bin = bins), by = NULL)
  merge(grid, dat, by = c(keys, "bin"), all.x = TRUE, sort = FALSE)
}

# Calculate all pairwise contrasts using matched participants and bins.
.emg_pairwise <- function(dat, condition_order) {
  if (length(condition_order) < 2L) {
    warning("At least two observed conditions are needed for paired differences.", call. = FALSE)
    return(NULL)
  }
  pairs <- utils::combn(condition_order, 2, simplify = FALSE)
  labels <- vapply(pairs, function(pair) paste(pair[2], "-", pair[1]), character(1))
  if (anyDuplicated(labels)) {
    stop("Condition names produce ambiguous contrast labels; rename the conditions.")
  }
  keys <- c("subject", "channel", "bin")
  out <- lapply(seq_along(pairs), function(i) {
    pair <- pairs[[i]]
    a <- dat[dat$condition == pair[1], c(keys, "value")]
    b <- dat[dat$condition == pair[2], c(keys, "value")]
    joined <- merge(a, b, by = keys, suffixes = c("_a", "_b"), sort = FALSE)
    joined$value <- joined$value_b - joined$value_a
    joined$value[!is.finite(joined$value)] <- NA_real_
    if (!any(is.finite(joined$value))) return(NULL)
    joined$condition <- labels[i]
    joined[c(keys, "condition", "value")]
  })
  keep <- !vapply(out, is.null, logical(1))
  if (any(!keep)) {
    warning("No valid paired observations for: ", paste(labels[!keep], collapse = ", "),
            call. = FALSE)
  }
  if (!any(keep)) return(NULL)
  out <- dplyr::bind_rows(out[keep])
  out$condition <- factor(out$condition, levels = labels[keep])
  out
}

# Summarize participant means or paired differences for plotting.
.emg_summary <- function(dat, error) {
  summary <- dplyr::group_by(dat, .data$channel, .data$condition, .data$bin)
  summary <- dplyr::summarise(summary, n_subjects = sum(is.finite(.data$value)),
                             se = if (sum(is.finite(.data$value)) > 1L) {
                               stats::sd(.data$value[is.finite(.data$value)]) /
                                 sqrt(sum(is.finite(.data$value)))
                             } else NA_real_,
                             value = if (any(is.finite(.data$value))) {
                               mean(.data$value[is.finite(.data$value)])
                             } else NA_real_, .groups = "drop")
  halfwidth <- summary$se
  if (error == "ci") {
    valid <- summary$n_subjects > 1L
    halfwidth[valid] <- stats::qt(.975, df = summary$n_subjects[valid] - 1L) *
      summary$se[valid]
  } else if (error == "none") {
    halfwidth[] <- NA_real_
  }
  summary$lower <- summary$value - halfwidth
  summary$upper <- summary$value + halfwidth
  summary
}

# Draw condition means or differences using the same plot specification.
.emg_timecourse <- function(dat, baseline_bins, show_individual, scales, error, ylab, title) {
  summary <- .emg_summary(dat, error)
  p <- ggplot2::ggplot(summary, ggplot2::aes(x = .data$bin, y = .data$value,
                                           colour = .data$condition, fill = .data$condition,
                                           group = .data$condition))
  if (length(baseline_bins)) {
    bins <- sort(unique(baseline_bins))
    p <- p + ggplot2::annotate("rect", xmin = bins - .5, xmax = bins + .5,
                              ymin = -Inf, ymax = Inf, fill = "grey85", alpha = .5)
  }
  p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60")
  if (show_individual) {
    p <- p + ggplot2::geom_line(data = dat,
                               ggplot2::aes(group = interaction(.data$subject, .data$condition)),
                               alpha = .12, linewidth = .3, na.rm = TRUE)
  }
  if (error != "none") {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                  alpha = .18, colour = NA, na.rm = TRUE)
  }
  p + ggplot2::geom_line(linewidth = 1, na.rm = TRUE) +
    ggplot2::facet_wrap(~ channel, scales = scales) +
    ggplot2::scale_colour_hue(aesthetics = c("colour", "fill")) +
    ggplot2::scale_x_continuous(breaks = function(x) {
      if (ceiling(x[1]) <= floor(x[2])) seq(ceiling(x[1]), floor(x[2]), by = 1)
      else numeric(0)
    }) +
    ggplot2::labs(x = "Time bin", y = ylab, title = title, colour = NULL, fill = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}
