library(fEMGprep)

# Signed bins preserve numerical results ----
set.seed(42)
df <- expand.grid(Subject = 1:3, channel = "EMG", epoch_1based = 1:8,
                  bin_index_1based = 1:6)
df$condition <- ifelse(df$epoch_1based <= 4, "A", "B")
df$rms_value <- runif(nrow(df), 1, 5)
shifted <- df
shifted$bin_index_1based <- shifted$bin_index_1based - 3L
run <- function(data, offset = 0L) {
  process_emg(data, ivs = "condition", binrange_outlierdetection = (1:6) + offset,
              binrange_excludeoutlier = (2:6) + offset, binrange_baseline = 1 + offset,
              binrange_std = (2:6) + offset, z_thresholds = rep(Inf, 4),
              show_progress = FALSE, bin_display = "none")
}
original <- run(df)
signed <- run(shifted, -3L)
stopifnot(any(signed$bin_index_1based < 0), any(signed$bin_index_1based == 0))
restored <- signed
restored$bin_index_1based <- restored$bin_index_1based + 3L
stopifnot(isTRUE(all.equal(original, restored)))
marked <- mark_emg_outliers(df, show_progress = FALSE)
marked_signed <- mark_emg_outliers(shifted, show_progress = FALSE)
marked_signed$bin_index_1based <- marked_signed$bin_index_1based + 3L
stopifnot(isTRUE(all.equal(marked, marked_signed)))
plots <- plot_emg(signed, min_epochs = 1, baseline_bins = -2:0, within_subject = TRUE)
stopifnot(inherits(plots$conditions, "ggplot"), inherits(plots$differences, "ggplot"))
stopifnot(all(-1:3 %in% plots$conditions$data$bin))
invisible(ggplot2::ggplot_build(plots$conditions))
invisible(ggplot2::ggplot_build(plots$differences))

# Validation ----
expect_error <- function(expr, text) {
  err <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(err, "error"), grepl(text, conditionMessage(err), fixed = TRUE))
}
for (id in c(-1, 0, 1.5, Inf)) {
  bad <- shifted
  bad$epoch_1based[1] <- id
  expect_error(mark_emg_outliers(bad, show_progress = FALSE), "positive integer epoch IDs")
  expect_error(run(bad, -3L), "positive integer epoch IDs")
}
for (bin in c(1.5, Inf, NaN, NA_real_)) {
  expect_error(process_emg(shifted, ivs = "condition", binrange_outlierdetection = bin,
                           show_progress = FALSE), "finite integer bin indices")
  expect_error(plot_emg(signed, min_epochs = 1, baseline_bins = bin), "finite integer bin indices")
}
