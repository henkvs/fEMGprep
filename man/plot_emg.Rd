% Companion Rd file; regenerate from R/plot_emg.R with devtools::document().
\name{plot_emg}
\alias{plot_emg}
\title{Plot facial EMG time courses and within-subject differences}
\usage{
plot_emg(
  data, condition = "condition", dv = "value_clean_std",
  within_subject = FALSE, min_epochs = 15, baseline_bins = NULL,
  show_individual = FALSE, condition_order = NULL,
  scales = c("free_y", "fixed", "free_x", "free"),
  error = c("se", "ci", "none")
,
  subject_col = "Subject", channel_col = "channel", bin_col = "bin_index_1based")
}
\arguments{
\item{subject_col}{Character string naming the subject column (default \code{Subject}).}
\item{channel_col}{Character string naming the channel column (default \code{channel}).}
\item{bin_col}{Character string naming the bin column (default \code{bin_index_1based}).}

\item{data}{A data frame returned by \code{process_emg()}, with columns
\code{Subject}, \code{channel}, \code{bin_index_1based}, and the specified
condition and value columns. Bin indices may be any finite integers, including zero and negative values. Each row should represent one epoch within a group.}
\item{condition}{Character string naming the condition column.}
\item{dv}{Character string naming the processed EMG value column.}
\item{within_subject}{Logical; calculate paired condition differences?}
\item{min_epochs}{Minimum number of finite epoch values required for a participant-level
mean within each condition, channel and bin.}
\item{baseline_bins}{Optional vector of finite integer baseline bins to shade (including zero and negative bins). Supply the bins
used for baseline correction; the default is no shading.}
\item{show_individual}{Logical; overlay individual participant trajectories?}
\item{condition_order}{Optional character vector specifying the order of all observed
conditions. Defaults to factor levels (if a factor) or first appearance in \code{data}.
Contrasts are calculated as later minus earlier conditions.}
\item{scales}{Facet scales: \code{"free_y"} (default), \code{"fixed"},
\code{"free_x"}, or \code{"free"}.}
\item{error}{Uncertainty ribbon: \code{"se"} (mean +/- 1 SEM), \code{"ci"}
(pointwise 95 percent t confidence interval), or \code{"none"}.}
}
\value{
A named list with \code{conditions} (a ggplot object) and \code{differences}
(a ggplot object or \code{NULL} when not requested or no valid pairs exist).
Each plot's \code{data} contains the plotted summary, including \code{n_subjects},
\code{value} (mean), \code{se}, \code{lower} and \code{upper}. In the difference
plot the \code{condition} column contains contrast labels.
}
\description{
Summarizes processed EMG data per participant, condition, channel and time bin,
then plots participant-weighted means and standard errors. Optionally computes
all pairwise within-subject condition differences before averaging.
}
\details{
Non-finite values do not count toward \code{min_epochs}. Successfully interpolated
finite values do count. Participants are weighted equally, irrespective of their number
of retained epochs. A difference requires both condition means to meet the threshold
in the same participant, channel and bin. Sample sizes may vary across bins and contrasts.

Ribbons around condition means are ordinary between-participant uncertainty intervals,
not within-subject corrected intervals. Difference ribbons are computed from paired
differences. Intervals are pointwise, not simultaneous, and are omitted when fewer
than two participants contribute. Missing bins within the observed bin range are
retained as missing values so that trajectories do not connect across them.
}
\examples{
\dontrun{
plots <- plot_emg(df3, "condition", within_subject = TRUE,
                  min_epochs = 15, baseline_bins = 4)
plots$conditions
plots$differences
}
}
