% Help page synchronized manually with roxygen comments in R/mark_outliers.R.
\name{mark_emg_outliers}
\alias{mark_emg_outliers}
\title{Mark outlier bins in facial EMG data}
\usage{
mark_emg_outliers(df, ivs = "condition", value_col = "rms_value",
                              z_thresholds = c(3.5, 3.5, 3.5, 3.5),
                              diagnostic_mode = FALSE, filter = NULL,
                              show_progress = TRUE,
  subject_col = "Subject", channel_col = "channel",
                             epoch_col = "epoch_1based", bin_col = "bin_index_1based")
}
\arguments{
\item{subject_col}{Character string naming the subject column (default \code{Subject}).}
\item{channel_col}{Character string naming the channel column (default \code{channel}).}
\item{epoch_col}{Character string naming the epoch column (default \code{epoch_1based}).}
\item{bin_col}{Character string naming the bin column (default \code{bin_index_1based}).}

\item{df}{A nonempty data frame with \code{Subject}, \code{channel}, \code{epoch_1based}, \code{bin_index_1based}, the condition columns in \code{ivs}, and a numeric EMG column. Epoch IDs must be positive integers; bin indices may be any finite integers, including zero and negative values. Within each subject and channel, an epoch must belong to one condition combination and each bin must occur at most once. Grouping identifiers must not be missing.}

\item{ivs}{Character vector of condition column names. Use \code{character(0)} to pool across conditions.}

\item{value_col}{Name of the numeric EMG column, e.g. \code{"rms_value"}. Missing values are allowed; infinite values are not.}

\item{z_thresholds}{Four nonnegative numeric thresholds, in order RMSz1 to RMSz4. Use \code{Inf} to prevent a metric from flagging an outlier.}

\item{diagnostic_mode}{Logical scalar, reserved for future use; currently has no effect.}

\item{filter}{Optional character scalar containing a dplyr filter expression, e.g. \code{"bin_index_1based \%in\% 3:20"}. Only matching rows enter the calculations.}

\item{show_progress}{Logical scalar; report processing stages and counts with messages when \code{TRUE}.}
}
\value{
The input data frame in its original row order, with numeric columns
  \code{RMSz1}, \code{RMSz2}, \code{RMSz3}, \code{RMSz4} and logical \code{is_outlier}. Existing columns
  with these names are replaced. The input is not modified by reference.
}
\description{
Computes four z-scores and flags a bin when any absolute z-score exceeds
its corresponding threshold.
}
\details{
RMSz1 and RMSz2 standardize the EMG value and its first difference within
subject, channel, condition and epoch. Differences are calculated between
successive selected rows ordered by bin index, not divided by elapsed time.
RMSz3 and RMSz4 standardize those same quantities across epochs, within
subject, channel, condition and bin. All four use the sample standard deviation.
The first selected bin has no derivative. Missing or undefined z-scores
are retained; a flag is TRUE if any available metric exceeds its threshold,
FALSE if all four comparisons are FALSE, and NA otherwise. Rows excluded
by the filter receive NA for all five output columns.
}
\references{
Berger, A., Mitschke, V., Dignath, D., Eder, A., & van Steenbergen,
  H. (2020). The face of control: Corrugator supercilii tracks aversive conflict
  signals in the service of adaptive cognitive control. Psychophysiology, 57, e13524.
}
\seealso{
\code{\link{process_emg}()}
}
\examples{
df <- expand.grid(Subject = 1, channel = "corrugator", epoch_1based = 1:4,
                  bin_index_1based = 1:5, condition = "A")
df$rms_value <- sqrt(seq_len(nrow(df)))
mark_emg_outliers(df, show_progress = FALSE)
}
