library(fEMGprep)

# Test data ----
set.seed(42)
df <- expand.grid(Subject = 1:2, channel = "corrugator", epoch_1based = 1:8,
                  bin_index_1based = 1:6)
df$condition <- ifelse(df$epoch_1based <= 4, "A", "B")
df$rms_value <- runif(nrow(df), 1, 5)
df <- df[sample(nrow(df)), ]
original <- df

expect_error <- function(expr, text) {
  err <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(err, "error"), grepl(text, conditionMessage(err), fixed = TRUE))
}

# Outlier detection ----
marked <- mark_EMG_outliers(df, filter = "bin_index_1based %in% 2:6", show_progress = FALSE)
stopifnot(identical(df, original), identical(marked$rms_value, df$rms_value),
          all(is.na(marked$is_outlier[df$bin_index_1based == 1])))
sel <- which(df$Subject == 1 & df$epoch_1based == 1 & df$bin_index_1based >= 2)
sel <- sel[order(df$bin_index_1based[sel])]
ref <- df$rms_value[sel]
stopifnot(isTRUE(all.equal(marked$RMSz1[sel], as.numeric(scale(ref)))),
          isTRUE(all.equal(marked$RMSz2[sel], as.numeric(scale(c(NA_real_, diff(ref)))))))
sel <- which(df$Subject == 1 & df$condition == "A" & df$bin_index_1based == 3)
stopifnot(isTRUE(all.equal(marked$RMSz3[sel], as.numeric(scale(df$rms_value[sel])))))
empty <- suppressWarnings(mark_EMG_outliers(df, filter = "FALSE", show_progress = FALSE))
stopifnot(nrow(empty) == nrow(df), all(is.na(empty$is_outlier)))

# Pipeline and numerical references ----
run <- function(method = "none", baseline = "subtraction", data = df, ...) {
  process_emg_data(data, ivs = "condition", binrange_outlierdetection = 1:6,
                   binrange_std = 2:6, binrange_baseline = 1, z_thresholds = rep(Inf, 4),
                   baseline_method = baseline, std_method = method, show_progress = FALSE, ...)
}
raw <- run()
stopifnot(nrow(raw) == nrow(df) * 5 / 6, !any(raw$epoch_contains_outlier_interpolated),
          isTRUE(all.equal(raw$value_clean_std, raw$rms_value - raw$BL)))
for (method in c("scale by pooled", "zscore by pooled", "scale by epoch", "zscore by epoch")) {
  out <- run(method)
  if (grepl("pooled", method)) {
    grp <- interaction(raw$Subject, raw$channel, drop = TRUE)
    for (g in unique(as.character(grp))) {
      i <- which(grp == g)
      avg <- aggregate(raw$value_clean_std[i], raw[i, c("condition", "bin_index_1based")], mean)$x
      expected <- raw$value_clean_std[i]
      if (startsWith(method, "zscore")) expected <- expected - mean(avg)
      stopifnot(isTRUE(all.equal(out$value_clean_std[i], expected / sd(avg))))
    }
  } else {
    grp <- interaction(raw$Subject, raw$channel, raw$bin_index_1based, drop = TRUE)
    for (g in unique(as.character(grp))) {
      i <- which(grp == g)
      x <- raw$value_clean_std[i]
      expected <- if (startsWith(method, "zscore")) x - mean(x) else x
      stopifnot(isTRUE(all.equal(out$value_clean_std[i], expected / sd(x))))
    }
  }
}
stopifnot(isTRUE(all.equal(run(baseline = "division")$value_clean_std, raw$rms_value / raw$BL)),
          isTRUE(all.equal(run(baseline = "none")$value_clean_std, raw$rms_value)))

# Validation ----
expect_error(mark_EMG_outliers(df[, setdiff(names(df), "Subject")]), "Missing required columns")
expect_error(mark_EMG_outliers(rbind(df, df[1, ])), "Duplicate Subject/channel/epoch/bin")
bad <- df; bad$condition[1] <- "other"
expect_error(mark_EMG_outliers(bad), "multiple condition combinations")
expect_error(mark_EMG_outliers(df, z_thresholds = c(1, 2)), "four nonnegative")
expect_error(mark_EMG_outliers(df, show_progress = NA), "TRUE or FALSE")
expect_error(process_emg_data(df, ivs = "condition", binrange_std = 100,
                              binrange_outlierdetection = 1:6), "does not select any observed bins")

# Reprocessing does not retain statistics from inactive methods ----
pooled <- run("scale by pooled")
rerun <- suppressWarnings(run(data = pooled))
stopifnot(!"value_mean_clean_SD" %in% names(rerun))
