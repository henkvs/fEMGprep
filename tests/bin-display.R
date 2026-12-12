library(fEMGprep)
overview <- getFromNamespace("emg_bin_overview", "fEMGprep")
ranges <- list(binrange_outlierdetection = 1:100, binrange_excludeoutlier = 8:78,
               binrange_baseline = 1:5, binrange_std = 6:100)
bins <- setdiff(1:100, 21:25)
for (unicode in c(FALSE, TRUE)) {
  txt <- overview(bins, ranges, 100, -500, "compressed", 100, unicode)
  stopifnot(grepl("-500 to 1500; 2000 to 9500", txt, fixed = TRUE),
            grepl("Unavailable bins: 21-25", txt, fixed = TRUE))
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  rows <- grep("^binrange_", lines, value = TRUE)
  stopifnot(length(rows) == 4L)
  starts <- regexpr("-?[0-9]+ to", rows)
  stopifnot(length(unique(starts)) == 1L)
}
small <- overview(c(1:5, 9:13), ranges, 100, -500, "matrix", 140, FALSE)
stopifnot(grepl("...", small, fixed = TRUE), grepl("Unavailable bins: 6-8", small, fixed = TRUE))
stopifnot(grepl("Each symbol represents", overview(1:1000, ranges, display = "auto", width = 80)))
stopifnot(grepl("None", overview(1:10, list(empty = numeric()), display = "matrix", width = 100)))
# Warnings do not stop processing or modify selected ranges.
df <- expand.grid(Subject = 1, channel = "c", epoch_1based = 1:4, bin_index_1based = 1:6,
                  condition = "A")
df$rms_value <- sqrt(seq_len(nrow(df)))
warn <- character()
out <- withCallingHandlers(process_emg(df, "condition", binrange_outlierdetection = c(2:4, 99),
  binrange_baseline = 1, binrange_std = 4:6, std_method = "none", z_thresholds = rep(Inf, 4),
  bin_display = "none", show_progress = FALSE), warning = function(w) {
    warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning")
  })
stopifnot(nrow(out) == 12, all(vapply(c("binrange_outlierdetection", "binrange_baseline", "binrange_std"),
  function(x) any(startsWith(warn, x)), logical(1))))
