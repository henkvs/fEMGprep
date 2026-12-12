# Format exact runs without expanding missing bin ranges.
emg_bin_runs <- function(x) {
  x <- sort(unique(x))
  if (!length(x)) return(matrix(numeric(), ncol = 2L))
  breaks <- which(diff(x) != 1)
  cbind(x[c(1L, breaks + 1L)], x[c(breaks, length(x))])
}

emg_run_text <- function(runs, binsize = NULL, bin1_start = NULL) {
  if (!nrow(runs)) return("None")
  fmt <- function(x) format(x, trim = TRUE, scientific = FALSE, digits = 15)
  if (!is.null(binsize) && !is.null(bin1_start)) {
    return(paste(paste(fmt(bin1_start + (runs[, 1] - 1) * binsize), "to",
                       fmt(bin1_start + runs[, 2] * binsize)), collapse = "; "))
  }
  paste(ifelse(runs[, 1] == runs[, 2], fmt(runs[, 1]),
               paste0(fmt(runs[, 1]), "-", fmt(runs[, 2]))), collapse = ", ")
}

emg_check_subset <- function(requested, available, arg, reference) {
  missing <- setdiff(requested, available)
  if (length(missing)) warning(arg, " contains bins outside ", reference, ": ",
                               emg_run_text(emg_bin_runs(missing)), ".", call. = FALSE)
  invisible(NULL)
}

emg_bin_overview <- function(available, ranges, binsize = NULL, bin1_start = NULL,
                             display = "auto", width = getOption("width"),
                             unicode = isTRUE(l10n_info()[["UTF-8"]])) {
  available <- sort(unique(available))
  ranges <- lapply(ranges, intersect, y = available)
  symbols <- if (unicode) c("\u25A0", "\u25AA", ".", "\u00D7") else c("#", "+", ".", "x")
  # Use ASCII if a symbol cannot occupy exactly one console column.
  if (any(nchar(symbols, type = "width") != 1L)) symbols <- c("#", "+", ".", "x")
  pad <- function(x, n, right = FALSE) {
    spaces <- strrep(" ", pmax(0, n - nchar(x, type = "width")))
    if (right) paste0(spaces, x) else paste0(x, spaces)
  }
  labels <- c("Available bins", names(ranges))
  label_width <- max(nchar(labels, type = "width")) + 2L
  timed <- !is.null(binsize) && !is.null(bin1_start)
  summaries <- vapply(c(list(available), ranges), function(x) {
    emg_run_text(emg_bin_runs(x), binsize, bin1_start)
  }, character(1))
  summary_title <- if (timed) "Time range (ms)" else "Bin ranges"
  gap_idx <- which(diff(available) > 1)
  gaps <- cbind(available[gap_idx] + 1, available[gap_idx + 1L] - 1)
  # Insert a gap marker between observed runs, without allocating missing bins.
  idx <- seq_along(available) + c(0L, cumsum(diff(available) > 1))
  headers <- rep("...", max(idx))
  headers[idx] <- format(available, trim = TRUE, scientific = FALSE)
  cell_width <- max(nchar(headers, type = "width"))
  matrix_width <- length(headers) * (cell_width + 1L) - 1L
  reserve <- max(nchar(summary_title), min(24L, max(nchar(summaries))))
  budget <- max(8L, width - label_width - reserve - 3L)
  compressed <- display == "compressed" || (display == "auto" && matrix_width > budget)
  lines <- c("EMG bin ranges")
  if (!is.null(binsize)) lines <- c(lines, paste0("Bin size: ", binsize, " ms",
    if (!is.null(bin1_start)) paste0(" | Bin 1 starts at ", bin1_start, " ms") else ""))
  if (compressed) {
    span <- max(available) - min(available) + 1
    target <- max(1, ceiling(span / budget))
    power <- 10^floor(log10(target))
    choices <- c(1, 2, 5, 10) * power
    group_size <- min(choices[choices >= target])
    ng <- ceiling(span / group_size)
    group <- function(x) floor((x - min(available)) / group_size) + 1
    counts <- tabulate(group(available), nbins = ng)
    capacities <- pmin(group_size, span - (seq_len(ng) - 1) * group_size)
    make_row <- function(x) {
      selected <- tabulate(group(x), nbins = ng)
      paste0(ifelse(counts == 0, symbols[4], ifelse(selected == 0, symbols[3],
        ifelse(selected == capacities, symbols[1], symbols[2]))), collapse = "")
    }
    rows <- vapply(c(list(available), ranges), make_row, character(1))
    first <- as.character(min(available)); last <- as.character(max(available))
    graph_width <- max(ng, nchar(first) + nchar(last) + 1L)
    axis <- paste0(first, strrep(" ", graph_width - nchar(first) - nchar(last)), last)
    lines <- c(lines, paste0(length(available), " available bins | Each symbol represents ",
                             group_size, " bin(s) (last group may be shorter)"),
               paste0(pad("Bin index", label_width), axis))
    blocks <- list(rows)
    graph_widths <- graph_width
  } else {
    # Split forced matrix output into blocks, maintaining the same cell width.
    per_block <- max(1L, floor((budget + 1L) / (cell_width + 1L)))
    if (display == "auto") per_block <- length(headers)
    columns <- split(seq_along(headers), ceiling(seq_along(headers) / per_block))
    blocks <- lapply(columns, function(cols) {
      row <- function(x) {
        cells <- rep("...", length(headers))
        cells[idx] <- ifelse(available %in% x, symbols[1], symbols[3])
        paste(pad(cells[cols], cell_width, TRUE), collapse = " ")
      }
      c(paste(pad(headers[cols], cell_width, TRUE), collapse = " "),
        vapply(ranges, row, character(1)))
    })
    graph_widths <- vapply(blocks, function(x) nchar(x[1], type = "width"), integer(1))
  }
  for (b in seq_along(blocks)) {
    rows <- blocks[[b]]
    gw <- graph_widths[b]
    prefix <- label_width + gw + 3L
    sw <- max(nchar(summary_title), width - prefix)
    rule <- strrep("-", prefix + sw)
    lines <- c(lines, rule, paste0(strrep(" ", prefix), summary_title))
    for (i in seq_along(labels)) {
      # Summaries are global, printed only in the first block.
      text <- if (b == 1L) strwrap(summaries[i], width = sw) else ""
      if (!length(text)) text <- ""
      lines <- c(lines, paste0(pad(labels[i], label_width), pad(rows[i], gw), "   ", text[1]))
      if (length(text) > 1L) lines <- c(lines, paste0(strrep(" ", prefix), text[-1]))
    }
    lines <- c(lines, rule)
  }
  legend <- if (compressed) paste0(symbols, c(" = all", " = partial (selection or availability)", " = none", " = unavailable")) else
    c(paste0(symbols[c(1, 3)], c(" = included", " = not included")), "... = unavailable")
  lines <- c(lines, strwrap(paste(legend, collapse = "    "), width = width))
  if (nrow(gaps)) lines <- c(lines, strwrap(paste0("Unavailable bins: ", emg_run_text(gaps)), width = width))
  paste(lines, collapse = "\n")
}
