#' EMG Envelope Extraction
#'
#' Extracts the amplitude envelope from EMG signals using various methods.
#' The RMS method computes root mean square over a sliding window. The Hilbert
#' method uses the analytic signal via the Hilbert transform. The lowpass method
#' rectifies the signal and applies a moving-average lowpass filter.
#' The RMS window includes the centre and both endpoints. Its radius is
#' half the rounded duration in samples, rounded down. At 1000 Hz, 50 ms
#' thus includes 25 samples on either side of the centre. The window is
#' clipped at the recording edges. A non-finite sample gives an NA result
#' only for windows that contain it, in the affected channel.
#'
#' @param x A PhysioExperiment object with EMG data.
#' @param method Envelope method: "rms" (root mean square), "hilbert"
#'   (Hilbert transform), or "lowpass" (rectification + lowpass filter).
#' @param window_ms Window size in milliseconds for RMS method (default: 50).
#' @param cutoff Cutoff frequency in Hz for lowpass method (default: 6).
#' @param assay_name Input assay name (default: first assay).
#' @param output_assay Output assay name (default: "envelope").
#' @return A PhysioExperiment object with an additional assay named
#'   \code{output_assay} containing the amplitude envelope. The envelope
#'   matrix has the same dimensions as the input (time x channels) with
#'   non-negative values representing instantaneous signal amplitude.
#' @seealso [emgAmplitudeNormalize()] for normalizing envelope values,
#'   [emgOnsetDetect()] for onset detection from envelope data,
#'   [emgFatigue()] for fatigue analysis using spectral features
#' @references De Luca, C.J. (1997). "The use of surface electromyography in
#'   biomechanics." Journal of Applied Biomechanics, 13(2), 135-163.
#'   doi:10.1123/jab.13.2.135
#' @references Merletti, R. & Parker, P.A. (2004). "Electromyography:
#'   Physiology, Engineering, and Non-Invasive Applications." Wiley-IEEE Press.
#'   doi:10.1002/0471678384
#' @examples
#' pe <- make_emg(n_time = 2000, n_channels = 4, sr = 1000)
#' pe <- emgEnvelope(pe, method = "rms", window_ms = 50)
#' dim(SummarizedExperiment::assay(pe, "envelope"))
#' @export
emgEnvelope <- function(x, method = c("rms", "hilbert", "lowpass"),
                        window_ms = 50, cutoff = 6,
                        assay_name = NULL, output_assay = "envelope") {
  stopifnot(inherits(x, "PhysioExperiment"))
  method <- match.arg(method)

  if (is.null(assay_name)) assay_name <- defaultAssay(x)
  data <- SummarizedExperiment::assay(x, assay_name)
  sr <- PhysioExperiment::assaySamplingRates(x)[[assay_name]]
  n_time <- nrow(data)
  n_channels <- ncol(data)

  envelope <- matrix(NA_real_, nrow = n_time, ncol = n_channels)

  if (method == "rms") {
    if (!is.numeric(window_ms) || length(window_ms) != 1L ||
        !is.finite(window_ms) || window_ms <= 0 || !is.finite(sr) || sr <= 0) {
      stop("RMS requires a positive finite window_ms and sampling rate.", call. = FALSE)
    }
    half_win <- min(n_time, round(window_ms / 1000 * sr) %/% 2)
    i <- seq_len(n_time)
    lo <- pmax.int(1, i - half_win)
    hi <- pmin.int(n_time, i + half_win)
    width <- hi - lo + 1

    for (ch in seq_len(n_channels)) {
      sig <- data[, ch]
      missing <- !is.finite(sig)
      if (any(missing)) sig[missing] <- 0
      cs <- c(0, cumsum(sig^2))
      rms <- sqrt((cs[hi + 1] - cs[lo]) / width)
      # A gap affects only windows that include it. Keep a separate count
      # so all subsequent window sums remain usable after the gap.
      if (any(missing)) {
        gaps <- c(0, cumsum(missing))
        rms[gaps[hi + 1] > gaps[lo]] <- NA_real_
      }
      envelope[, ch] <- rms
    }

  } else if (method == "hilbert") {
    for (ch in seq_len(n_channels)) {
      sig <- data[, ch]
      n <- length(sig)
      if (n <= 2L) {
        # DC and (for n = 2) Nyquist have no analytic quadrature component.
        envelope[, ch] <- abs(sig)
        next
      }
      ft <- fft(sig)
      h <- rep(0, n)
      h[1] <- 1
      if (n %% 2 == 0) h[n / 2 + 1] <- 1
      h[2:((n + 1L) %/% 2L)] <- 2
      analytic <- fft(ft * h, inverse = TRUE) / n
      envelope[, ch] <- Mod(analytic)
    }

  } else if (method == "lowpass") {
    rectified <- abs(data)
    nyquist <- sr / 2
    if (cutoff >= nyquist) {
      warning("Cutoff frequency >= Nyquist, returning rectified signal", call. = FALSE)
      envelope <- rectified
    } else {
      window_samples <- max(1L, as.integer(round(sr / cutoff / 2)))
      for (ch in seq_len(n_channels)) {
        sig <- rectified[, ch]
        kernel <- rep(1 / window_samples, window_samples)
        filtered <- stats::filter(sig, kernel, sides = 2)
        envelope[, ch] <- as.numeric(filtered)
        na_idx <- which(is.na(envelope[, ch]))
        if (length(na_idx) > 0) {
          envelope[na_idx, ch] <- rectified[na_idx, ch]
        }
      }
    }
  }

  dimnames(envelope) <- dimnames(data)
  assays <- SummarizedExperiment::assays(x)
  assays[[output_assay]] <- envelope
  SummarizedExperiment::assays(x) <- assays

  x <- PhysioExperiment::inheritAssaySamplingRate(x, assay_name, output_assay)
  .recordProv(activity = "emgEnvelope", x, input_assay = assay_name, output_assay = output_assay,
              .package = "PhysioEMG")
}

#' Normalize EMG Amplitude
#'
#' Normalizes EMG amplitude data by a per-channel reference value.
#' \code{"mvc"} divides by the per-channel maximum of a maximum-voluntary-
#' contraction trial (percentage-of-MVC). \code{"peak"} divides by the
#' within-trial peak so each channel ranges from 0 to 1. \code{"rvc"} divides by
#' the per-channel mean amplitude of a sub-maximal reference voluntary
#' contraction trial (percentage-of-RVC). \code{"dynamic_peak"} divides by a
#' centered moving maximum, tracking a time-varying peak within the trial.
#'
#' Input is assumed to be amplitude data (a rectified signal or an
#' [emgEnvelope()] output). MVC and RVC normalization are scale-invariant to a
#' gain applied to both the signal and its reference trial.
#' MVC and RVC channels are matched by `colData` label, falling back to column
#' names. Labels must be unique and match. If neither input has labels or names,
#' channels are matched by position. A missing, non-finite or non-positive
#' MVC, RVC or peak denominator gives a warning and missing values for the
#' affected channel.
#'
#' @param x A PhysioExperiment object (amplitude data).
#' @param method Normalization method: "mvc" (maximum voluntary contraction),
#'   "peak" (within-trial peak), "rvc" (sub-maximal reference voluntary
#'   contraction), or "dynamic_peak" (centered moving maximum).
#' @param mvc_data A PhysioExperiment containing MVC trial data (required for
#'   "mvc"). Must have the same number of channels as \code{x}.
#' @param rvc_data A PhysioExperiment containing the sub-maximal reference-task
#'   data (required for "rvc"). Must have the same number of channels as
#'   \code{x}.
#' @param rvc_window Optional window. For "rvc", a length-2 numeric
#'   \code{c(start, end)} in seconds (start inclusive, end exclusive)
#'   selecting the portion of \code{rvc_data}
#'   over which the mean reference amplitude is computed (default: the whole
#'   reference trial). For "dynamic_peak", the moving-maximum window length in
#'   seconds (default: 0.5).
#' @param assay_name Assay to normalize (default: first assay).
#' @param output_assay Output assay name (default: "normalized").
#' @return A PhysioExperiment object with an additional assay named
#'   \code{output_assay} containing normalized amplitude values. For "peak" and
#'   "dynamic_peak", values are scaled to a peak. For "mvc"/"rvc", values are
#'   proportions of the reference (multiply by 100 for percentage-of-MVC /
#'   percentage-of-RVC).
#' @seealso [emgEnvelope()] for computing amplitude envelopes prior to
#'   normalization, [emgAmplitudeFeatures()] for windowed amplitude features,
#'   [emgFatigue()] for fatigue analysis,
#'   [emgOnsetDetect()] for muscle activation onset detection
#' @references De Luca, C.J. (1997). "The use of surface electromyography in
#'   biomechanics." Journal of Applied Biomechanics, 13(2), 135-163.
#'   doi:10.1123/jab.13.2.135
#' @references Yang, J.F. & Winter, D.A. (1984). "Electromyographic amplitude
#'   normalization methods: improving their sensitivity as diagnostic tools in
#'   gait analysis." Archives of Physical Medicine and Rehabilitation, 65(9),
#'   517-521.
#' @references Burden, A. & Bartlett, R. (1999). "Normalisation of EMG amplitude:
#'   an evaluation and comparison of old and new methods." Medical Engineering &
#'   Physics, 21(4), 247-257. doi:10.1016/S1350-4533(99)00054-5
#' @export
#' @examples
#' set.seed(1)
#' amp <- matrix(abs(rnorm(1000 * 2, sd = 0.3)), nrow = 1000, ncol = 2)
#' pe <- PhysioExperiment(
#'   assays = list(raw = amp),
#'   colData = S4Vectors::DataFrame(label = c("EMG1", "EMG2"),
#'                                  type = c("EMG", "EMG")),
#'   samplingRate = 1000)
#' # percentage-of-RVC using a sub-maximal reference (here, the trial itself)
#' pe_rvc <- emgAmplitudeNormalize(pe, method = "rvc", rvc_data = pe)
#' colMeans(SummarizedExperiment::assay(pe_rvc, "normalized"))  # ~ 1
emgAmplitudeNormalize <- function(x, method = c("mvc", "peak", "rvc",
                                                "dynamic_peak"),
                                   mvc_data = NULL, rvc_data = NULL,
                                   rvc_window = NULL, assay_name = NULL,
                                   output_assay = "normalized") {
  stopifnot(inherits(x, "PhysioExperiment"))
  method <- match.arg(method)

  if (is.null(assay_name)) assay_name <- defaultAssay(x)
  data <- SummarizedExperiment::assay(x, assay_name)
  n_channels <- ncol(data)

  if (method %in% c("mvc", "rvc", "peak")) {
    reference <- data
    if (method != "peak") {
      ref <- if (method == "mvc") mvc_data else rvc_data
      if (is.null(ref)) {
        stop(method, "_data is required for ", toupper(method), " normalization",
             call. = FALSE)
      }
      stopifnot(inherits(ref, "PhysioExperiment"))
      reference <- SummarizedExperiment::assay(ref, assay_name)
      if (ncol(reference) != n_channels) {
        stop(method, "_data must have the same number of channels", call. = FALSE)
      }
      idx <- .emg_reference_order(x, ref)
    }
    if (method == "rvc") {
      if (!is.null(rvc_window)) {
        sr_ref <- PhysioExperiment::assaySamplingRates(rvc_data)[[assay_name]]
        stopifnot(is.numeric(rvc_window), length(rvc_window) == 2L,
                  all(is.finite(rvc_window)), rvc_window[1] < rvc_window[2],
                  length(sr_ref) == 1L, is.finite(sr_ref), sr_ref > 0)
        times <- (seq_len(nrow(reference)) - 1L) / sr_ref
        selected <- times >= rvc_window[1] & times < rvc_window[2]
        if (!any(selected)) stop("rvc_window contains no samples.", call. = FALSE)
        reference <- reference[selected, , drop = FALSE]
      }
      scale <- colMeans(abs(reference), na.rm = TRUE)
    } else {
      scale <- apply(reference, 2, function(v) {
        if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
      })
    }
    if (method != "peak") scale <- scale[idx]
    bad <- !is.finite(scale) | scale <= 0
    if (any(bad)) {
      warning("Missing, non-finite or non-positive reference amplitude in channel(s) ",
              paste(which(bad), collapse = ", "), ". Returning NA for those channels.",
              call. = FALSE)
      scale[bad] <- NA_real_
    }
    normalized <- sweep(data, 2, scale, "/")
  } else if (method == "dynamic_peak") {
    win_sec <- if (is.null(rvc_window)) 0.5 else rvc_window[1]
    stopifnot(is.numeric(win_sec), length(win_sec) >= 1L, win_sec[1] > 0)
    sr <- PhysioExperiment::assaySamplingRates(x)[[assay_name]]
    win_samp <- max(1L, as.integer(round(win_sec[1] * sr)))
    normalized <- data
    for (ch in seq_len(n_channels)) {
      mmax <- .rolling_max_centered(abs(data[, ch]), win_samp)
      mmax[mmax == 0] <- NA_real_
      normalized[, ch] <- data[, ch] / mmax
    }
  }

  dimnames(normalized) <- dimnames(data)
  assays <- SummarizedExperiment::assays(x)
  assays[[output_assay]] <- normalized
  SummarizedExperiment::assays(x) <- assays

  x <- PhysioExperiment::inheritAssaySamplingRate(x, assay_name, output_assay)
  .recordProv(x, activity = "emgAmplitudeNormalize", input_assay = assay_name,
              output_assay = output_assay)
}

.emg_reference_order <- function(x, ref) {
  labels <- function(pe) {
    ids <- SummarizedExperiment::colData(pe)[["label"]]
    if (is.null(ids)) ids <- colnames(pe)
    as.character(ids)
  }
  ids <- labels(x)
  ref_ids <- labels(ref)
  if (!length(ids) && !length(ref_ids)) return(seq_len(ncol(x)))
  valid <- function(v) length(v) == ncol(x) && !anyNA(v) &&
    all(nzchar(trimws(v))) && !anyDuplicated(v)
  idx <- match(ids, ref_ids)
  if (!valid(ids) || !valid(ref_ids) || anyNA(idx)) {
    stop("Channel labels must be unique and match between signal and reference.",
         call. = FALSE)
  }
  idx
}

# Centered moving maximum over a window of `w` samples. Internal helper for
# emgAmplitudeNormalize(method = "dynamic_peak").
.rolling_max_centered <- function(v, w) {
  n <- length(v)
  if (n == 0L) return(v)
  half <- w %/% 2L
  out <- numeric(n)
  for (i in seq_len(n)) {
    lo <- if (i - half < 1L) 1L else i - half
    hi <- if (i + half > n) n else i + half
    out[i] <- max(v[lo:hi])
  }
  out
}
