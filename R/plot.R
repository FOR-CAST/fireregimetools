#' Fire-size distribution histogram with median-size-per-bin overlay
#'
#' Draws the fire-size distribution the way the `burnSummaries` module does: a
#' histogram of `log(fire size)` (the number of fires per size bin, left axis)
#' overlaid with the median `log(fire size)` within each bin (right/secondary
#' axis). Non-positive and non-finite sizes are dropped.
#'
#' With `count_col`, each row of `sizes` stands for that many fires of its size:
#' a size-frequency table gives the same bars and medians as the fires it
#' counts, so many fires can be plotted without holding one value per fire.
#'
#' @param sizes A `data.frame` of fire records (with column `size_col`) or a bare
#'   numeric vector of fire sizes. `NULL`, empty, or all-non-positive input returns
#'   `NULL`.
#' @param size_col Name of the fire-size column when `sizes` is a `data.frame`
#'   (default `"size"`).
#' @param size_unit Unit label for the size axis (default `"ha"`).
#' @param binwidth Width of the `log(size)` bins (default `0.5`).
#' @param title Optional plot title.
#' @param count_col Optional name of a column of `sizes` (a `data.frame`) holding
#'   the number of fires of each row's size: whole numbers, 0 or more. `NULL` (the
#'   default) counts each row as one fire.
#'
#' @return A `ggplot` object, or `NULL` for empty input.
#'
#' @export
fire_size_histogram <- function(
  sizes,
  size_col = "size",
  size_unit = "ha",
  binwidth = 0.5,
  title = NULL,
  count_col = NULL
) {
  s <- if (is.data.frame(sizes)) sizes[[size_col]] else sizes
  n <- if (is.null(count_col)) {
    rep(1, length(s))
  } else {
    if (!is.character(count_col) || length(count_col) != 1L || is.na(count_col)) {
      stop("fire_size_histogram(): `count_col` must be NULL or one column name", call. = FALSE)
    }
    if (!is.data.frame(sizes)) {
      stop("fire_size_histogram(): `count_col` needs `sizes` to be a data frame", call. = FALSE)
    }
    if (!count_col %in% names(sizes)) {
      stop("fire_size_histogram(): `sizes` has no column `", count_col, "`", call. = FALSE)
    }
    as.numeric(sizes[[count_col]])
  }
  if (!all(is.finite(n) & n >= 0 & n == round(n))) {
    stop("fire_size_histogram(): fire counts must be whole numbers, 0 or more", call. = FALSE)
  }
  keep <- is.finite(s) & s > 0 & n > 0
  s <- s[keep]
  n <- n[keep]
  if (!length(s)) {
    return(invisible(NULL))
  }
  logsize <- log(s)
  upper <- ceiling(max(logsize) / binwidth) * binwidth
  breaks <- seq(0, max(upper, binwidth), binwidth)
  bins <- cut(logsize, breaks, include.lowest = TRUE)
  ## the fires in each bin and their median log size, as table() and median() give them from one
  ## value per fire
  inBin <- split(seq_along(logsize), bins)
  counts <- as.integer(vapply(inBin, function(i) sum(n[i]), numeric(1)))
  med_log <- vapply(
    inBin,
    function(i) count_median(logsize[i], n[i]),
    numeric(1),
    USE.NAMES = FALSE
  )
  mids <- breaks[-length(breaks)] + binwidth / 2

  ## scale the median trace onto the count axis, then invert on the secondary axis
  max_count <- max(counts)
  max_med <- max(med_log, na.rm = TRUE)
  scale <- if (is.finite(max_med) && max_med > 0) max_count / max_med else 1

  bars <- data.frame(mid = mids, count = counts)
  pts <- data.frame(mid = mids, med = med_log)
  pts <- pts[is.finite(pts$med), , drop = FALSE]

  y2col <- "darkred"
  ggplot2::ggplot(bars, ggplot2::aes(x = .data[["mid"]], y = .data[["count"]])) +
    ggplot2::geom_col(width = binwidth, alpha = 0.5, fill = "grey20") +
    ggplot2::geom_point(
      data = pts,
      mapping = ggplot2::aes(x = .data[["mid"]], y = .data[["med"]] * scale),
      colour = y2col
    ) +
    ggplot2::scale_y_continuous(
      "number of fires",
      sec.axis = ggplot2::sec_axis(
        ~ . / scale,
        name = paste0("median log[fire size] (", size_unit, ")")
      )
    ) +
    ggplot2::labs(x = paste0("log[fire size] (", size_unit, ")"), title = title) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.title.y.right = ggplot2::element_text(colour = y2col),
      axis.text.y.right = ggplot2::element_text(colour = y2col)
    )
}

## The median of the values `x` when value `x[i]` occurs `n[i]` times: `stats::median()` of the
## expanded values, computed the same way (the middle value, or the mean of the two middle values),
## without expanding them. `NA` when there are none.
count_median <- function(x, n) {
  total <- sum(n)
  if (total == 0) {
    return(NA_real_)
  }
  o <- order(x)
  x <- x[o]
  upto <- cumsum(n[o])
  half <- (total + 1) %/% 2
  at <- function(k) x[which(upto >= k)[1L]]
  if (total %% 2 == 1) at(half) else mean(c(at(half), at(half + 1)))
}
