library(fEMGprep)

# Compare default and custom schemas ----
set.seed(42)
df <- expand.grid(Subject = 1:3, channel = c("EMG1", "EMG2"),
                  epoch_1based = 1:8, bin_index_1based = 1:20)
df$condition <- ifelse(df$epoch_1based <= 4, "A", "B")
df$rms_value <- runif(nrow(df), 1, 5)
custom <- df
names(custom) <- c("participant ID", "muscle", "trial", "time bin", "stimulus", "amplitude")
ids <- list(subject_col = "participant ID", channel_col = "muscle",
            epoch_col = "trial", bin_col = "time bin")
restore_names <- function(x) {
  names(x)[match(names(custom), names(x))] <- names(df)
  x
}
a <- mark_EMG_outliers(df, filter = "bin_index_1based %in% 3:20", show_progress = FALSE)
b <- do.call(mark_EMG_outliers, c(list(df = custom, ivs = "stimulus", value_col = "amplitude",
             filter = "`time bin` %in% 3:20", show_progress = FALSE), ids))
stopifnot(isTRUE(all.equal(a, restore_names(b))))
for (method in c("none", "scale by pooled", "zscore by pooled", "scale by epoch", "zscore by epoch")) {
  args <- list(std_method = method, z_thresholds = rep(Inf, 4), show_progress = FALSE)
  a <- do.call(process_emg_data, c(list(df = df, ivs = "condition"), args))
  b <- do.call(process_emg_data, c(list(df = custom, ivs = "stimulus", dv = "amplitude"), ids, args))
  stopifnot(all(b$dv == "amplitude"))
  b$dv <- "rms_value"
  stopifnot(isTRUE(all.equal(a, restore_names(b))))
}
pa <- plot_emg(a, within_subject = TRUE, min_epochs = 1)
pb <- plot_emg(b, condition = "stimulus", within_subject = TRUE, min_epochs = 1,
               subject_col = "participant ID", channel_col = "muscle", bin_col = "time bin")
stopifnot(isTRUE(all.equal(pa$conditions$data, pb$conditions$data)),
          isTRUE(all.equal(pa$differences$data, pb$differences$data)))
