test_that("emgEnvelope RMS (prefix-sum) matches the naive O(n*window) reference", {
  set.seed(7)
  x <- make_emg(n_time = 5000, n_channels = 1, sr = 1000)
  env <- SummarizedExperiment::assay(
    emgEnvelope(x, method = "rms", window_ms = 50), "envelope"
  )
  sig <- SummarizedExperiment::assay(x, defaultAssay(x))[, 1]
  sig_sq <- sig^2
  ws <- max(1L, as.integer(round(50 / 1000 * 1000)))  # window in samples
  hw <- ws %/% 2
  ref <- vapply(seq_along(sig), function(i) {
    lo <- max(1L, i - hw); hi <- min(length(sig), i + hw)
    sqrt(sum(sig_sq[lo:hi]) / (hi - lo + 1))
  }, numeric(1))

  expect_equal(as.numeric(env[, 1]), ref, tolerance = 1e-10)
})

test_that("RMS resumes after each gap, independently for each channel", {
  raw <- cbind(a = c(1, 2, NA, 4:10), b = c(1:6, Inf, 8:10))
  pe <- PhysioExperiment(assays = list(raw = raw), samplingRate = 1000)
  for (width in c(1, 3, 4, 25)) {
    radius <- width %/% 2
    expected <- apply(raw, 2, function(v) vapply(seq_along(v), function(i) {
      window <- v[abs(seq_along(v) - i) <= radius]
      if (all(is.finite(window))) sqrt(mean(window^2)) else NA_real_
    }, numeric(1)))
    got <- SummarizedExperiment::assay(emgEnvelope(pe, window_ms = width), "envelope")
    expect_equal(got, expected, tolerance = 1e-12)
  }
  expect_error(emgEnvelope(pe, window_ms = 0), "window_ms")
  expect_error(emgEnvelope(pe, window_ms = Inf), "window_ms")
})

test_that("Hilbert envelope of one or two samples has no quadrature component", {
  for (v in list(-3, c(-3, 7))) {
    pe <- PhysioExperiment(assays = list(raw = matrix(v)), samplingRate = 1000)
    got <- SummarizedExperiment::assay(emgEnvelope(pe, method = "hilbert"), "envelope")
    expect_equal(as.vector(got), abs(v))
  }
})

test_that("short recordings have a valid one-based burst window", {
  for (n in 1:3) {
    expect_no_warning(x <- make_emg(n_time = n, n_channels = 3))
    expect_no_warning(y <- make_emg_contraction(n_time = n))
    expect_equal(dim(SummarizedExperiment::assay(x)), c(n, 3L))
    expect_equal(dim(SummarizedExperiment::assay(y)), c(n, 1L))
  }
})
