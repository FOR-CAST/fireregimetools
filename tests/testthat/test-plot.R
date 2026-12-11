test_that("fire_size_histogram returns a ggplot from a vector or data frame", {
  withr::local_seed(1)
  sizes <- stats::rlnorm(200, meanlog = 3, sdlog = 1.5)

  p_vec <- fire_size_histogram(sizes)
  expect_s3_class(p_vec, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_vec))

  p_df <- fire_size_histogram(data.frame(size = sizes), size_col = "size")
  expect_s3_class(p_df, "ggplot")
})

test_that("fire_size_histogram returns NULL for empty or non-positive input", {
  expect_null(fire_size_histogram(numeric(0)))
  expect_null(fire_size_histogram(c(0, -1, NA)))
  expect_null(fire_size_histogram(data.frame(size = numeric(0))))
})

## The bars and medians before `count_col`: table() and median() of one value per fire. A size-frequency
## table must give exactly these.
histogram_data_per_fire <- function(s, binwidth = 0.5) {
  s <- s[is.finite(s) & s > 0]
  logsize <- log(s)
  upper <- ceiling(max(logsize) / binwidth) * binwidth
  breaks <- seq(0, max(upper, binwidth), binwidth)
  bins <- cut(logsize, breaks, include.lowest = TRUE)
  mids <- breaks[-length(breaks)] + binwidth / 2
  pts <- data.frame(mid = mids, med = as.numeric(tapply(logsize, bins, stats::median)))
  list(
    bars = data.frame(mid = mids, count = as.integer(table(bins))),
    pts = pts[is.finite(pts$med), , drop = FALSE]
  )
}

plotted <- function(p) list(bars = p$data, pts = p$layers[[2]]$data)

test_that("fire_size_histogram() draws what table() and median() give from one value per fire", {
  withr::local_seed(2)
  ## whole cell counts at 6.25 ha, as a fire model records them; sizes below 1 ha fall outside the bins
  for (s in list(
    round(stats::rlnorm(500, 1, 1.5)) * 6.25,
    c(0.5, 1, 1, 2, 2, 2, 3, 3, 3, 3), ## bins with odd and even counts
    c(7, 7)
  )) {
    expect_identical(plotted(fire_size_histogram(s)), histogram_data_per_fire(s))
  }
})

test_that("a size-frequency table gives the same bars and medians as the fires it counts", {
  withr::local_seed(3)
  s <- c(round(stats::rlnorm(2000, 1, 1.5)), 0, 0, NA)
  freq <- as.data.frame(table(size = s), stringsAsFactors = FALSE)
  freq$size <- as.numeric(freq$size)
  freq <- rbind(freq, data.frame(size = c(5, 1e6), Freq = c(0L, 0L))) ## no fires of these sizes
  freq <- freq[sample(nrow(freq)), ]
  ref <- fire_size_histogram(data.frame(size = s), size_col = "size")
  tab <- fire_size_histogram(freq, size_col = "size", count_col = "Freq")
  expect_identical(plotted(tab), plotted(ref))
  expect_identical(plotted(tab), histogram_data_per_fire(s))
  expect_identical(
    ggplot2::layer_data(tab, 2)[c("x", "y")],
    ggplot2::layer_data(ref, 2)[c("x", "y")]
  )
})

test_that("the median of counted values is median() of the values repeated", {
  withr::local_seed(4)
  for (i in 1:50) {
    x <- stats::rnorm(sample(1:6, 1))
    n <- sample(0:4, length(x), replace = TRUE)
    if (sum(n) == 0) {
      expect_identical(count_median(x, n), NA_real_)
    } else {
      expect_identical(count_median(x, n), stats::median(rep(x, n)))
    }
  }
})

test_that("fire counts must be whole numbers in a column of a data frame", {
  d <- data.frame(size = c(1, 2), n = c(1, 2))
  expect_error(fire_size_histogram(c(1, 2), count_col = "n"), "data frame")
  expect_error(fire_size_histogram(d, count_col = "m"), "no column `m`")
  for (bad in list(c("n", "size"), 2, NA_character_, character(0))) {
    expect_error(
      fire_size_histogram(d, count_col = bad),
      "`count_col` must be NULL or one column name"
    )
  }
  d$n <- c(1, 0.5)
  expect_error(fire_size_histogram(d, count_col = "n"), "whole numbers")
  d$n <- c(1, -1)
  expect_error(fire_size_histogram(d, count_col = "n"), "whole numbers")
  d$n <- c(0, 0)
  expect_null(fire_size_histogram(d, count_col = "n"))
})
