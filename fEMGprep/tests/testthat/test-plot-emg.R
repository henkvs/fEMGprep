# Example data with unequal condition coverage and an unobserved bin.
make_plot_emg_data <- function() {
  dat <- expand.grid(Subject = c("S1", "S2", "S3"), condition = c("A", "B"),
                     bin_index_1based = c(1, 3), channel = c("EMG1", "EMG2"),
                     epoch_1based = 1:2, stringsAsFactors = FALSE)
  subject <- match(dat$Subject, c("S1", "S2", "S3"))
  dat$value_clean_std <- subject + (dat$condition == "B") * c(1, 3, 100)[subject]
  dat$value_clean_std[dat$Subject == "S3" & dat$condition == "B" &
                        dat$epoch_1based == 2] <- NA_real_
  dat
}

test_that("condition means use equal participant weights and finite epoch counts", {
  dat <- make_plot_emg_data()
  plots <- plot_emg(dat, min_epochs = 2)
  expect_s3_class(plots$conditions, "ggplot")
  expect_null(plots$differences)
  s <- subset(plots$conditions$data, channel == "EMG1" & bin == 1)
  expect_equal(s$value[s$condition == "A"], 2)
  expect_equal(s$value[s$condition == "B"], 3.5)
  expect_equal(s$n_subjects[s$condition == "A"], 3)
  expect_equal(s$n_subjects[s$condition == "B"], 2)
  gap <- subset(plots$conditions$data, bin == 2)
  expect_true(nrow(gap) > 0)
  expect_true(all(is.na(gap$value)))
  expect_true(all(gap$n_subjects == 0))
  expect_error(plot_emg(dat, min_epochs = 3), "No participant-level means")
})

test_that("paired differences use only matched valid observations", {
  dat <- make_plot_emg_data()
  plots <- plot_emg(dat, within_subject = TRUE, min_epochs = 2)
  s <- subset(plots$differences$data, channel == "EMG1" & bin == 1)
  expect_s3_class(plots$differences, "ggplot")
  expect_equal(as.character(s$condition), "B - A")
  expect_equal(s$value, 2)
  expect_equal(s$n_subjects, 2)
  expect_equal(s$se, 1)
  expect_equal(s$lower, 1)
  expect_equal(s$upper, 3)
  gap <- subset(plots$differences$data, bin == 2)
  expect_true(all(is.na(gap$value)))
  expect_true(all(gap$n_subjects == 0))
})

test_that("all pairwise contrasts respect factor or explicit condition order", {
  dat <- make_plot_emg_data()
  third <- subset(dat, condition == "A")
  third$condition <- "C"
  third$value_clean_std <- third$value_clean_std + 5
  dat <- rbind(dat, third)
  dat$condition <- factor(dat$condition, levels = c("C", "A", "B"))
  plots <- plot_emg(dat, within_subject = TRUE, min_epochs = 2)
  expect_equal(levels(plots$differences$data$condition), c("A - C", "B - C", "B - A"))
  plots <- plot_emg(dat, within_subject = TRUE, min_epochs = 2,
                    condition_order = c("B", "A", "C"))
  s <- subset(plots$differences$data, channel == "EMG1" & bin == 1 & condition == "A - B")
  expect_equal(s$value, -2)
  expect_error(plot_emg(dat, condition_order = c("A", "B")), "each observed condition")
})

test_that("participants with an absent condition do not prevent plotting", {
  dat <- subset(make_plot_emg_data(), !(Subject == "S3" & condition == "B"))
  plots <- plot_emg(dat, within_subject = TRUE, min_epochs = 2, show_individual = TRUE,
                    baseline_bins = c(1, 3))
  s <- subset(plots$differences$data, channel == "EMG1" & bin == 1)
  expect_equal(s$n_subjects, 2)
  expect_equal(s$value, 2)
  expect_error(ggplot2::ggplot_build(plots$conditions), NA)
  expect_error(ggplot2::ggplot_build(plots$differences), NA)
})

test_that("unpaired conditions produce a warning and no difference plot", {
  dat <- subset(make_plot_emg_data(), (Subject == "S1" & condition == "A") |
                  (Subject == "S2" & condition == "B"))
  expect_warning(plots <- plot_emg(dat, within_subject = TRUE, min_epochs = 2),
                 "No valid paired observations")
  expect_s3_class(plots$conditions, "ggplot")
  expect_null(plots$differences)
  expect_warning(plots <- plot_emg(subset(dat, condition == "A"), within_subject = TRUE,
                                   min_epochs = 2), "At least two observed conditions")
  expect_null(plots$differences)
})

test_that("custom columns and uncertainty options are supported", {
  dat <- make_plot_emg_data()
  names(dat)[names(dat) == "condition"] <- "stimulus"
  names(dat)[names(dat) == "value_clean_std"] <- "response"
  plots <- plot_emg(dat, "stimulus", dv = "response", within_subject = TRUE,
                    min_epochs = 2, error = "ci")
  s <- subset(plots$differences$data, channel == "EMG1" & bin == 1)
  expect_equal(s$upper, 2 + stats::qt(.975, 1))
  expect_equal(s$lower, 2 - stats::qt(.975, 1))
  plots <- plot_emg(dat, "stimulus", dv = "response", min_epochs = 2, error = "none")
  expect_true(all(is.na(plots$conditions$data$lower)))
  expect_error(ggplot2::ggplot_build(plots$conditions), NA)
})

test_that("a single contributing participant has a mean but no uncertainty ribbon", {
  dat <- subset(make_plot_emg_data(), Subject == "S1")
  plots <- plot_emg(dat, within_subject = TRUE, min_epochs = 2)
  s <- subset(plots$differences$data, channel == "EMG1" & bin == 1)
  expect_equal(s$value, 1)
  expect_equal(s$n_subjects, 1)
  expect_true(is.na(s$se))
  expect_true(is.na(s$lower))
  expect_true(is.na(s$upper))
  expect_error(ggplot2::ggplot_build(plots$differences), NA)
})
