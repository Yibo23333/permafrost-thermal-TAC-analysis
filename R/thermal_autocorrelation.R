# Monthly lag-1 thermal autocorrelation (TAC), variance and indicator trends.
# Each temperature input represents one borehole and one depth interval.
# For ground temperature, average over depth before computing monthly means.

# Average the available finite daily temperatures within each calendar month.
# The reconstruction calendar excludes 29 February. Missing days carry no
# weight; the output contains only months with supplied non-leap dates.
monthly_temperature <- function(dates, temperature) {
  if (!inherits(dates, "Date") || !length(dates) || any(!is.finite(dates)) ||
      anyDuplicated(dates)) {
    stop("Supply one valid Date per day for a single series.")
  }
  if (!is.numeric(temperature) || !is.null(dim(temperature)) ||
      length(temperature) != length(dates) || any(is.infinite(temperature))) {
    stop("Supply one numeric temperature per date; use NA for missing days.")
  }
  keep <- format(dates, "%m-%d") != "02-29"
  if (!any(keep)) stop("The input contains no dates on the reconstruction calendar.")
  month <- format(dates[keep], "%Y-%m")
  means <- vapply(split(temperature[keep], month), mean, numeric(1), na.rm = TRUE)
  means[is.nan(means)] <- NA_real_
  data.frame(date = as.Date(paste0(names(means), "-15")),
             temperature = unname(means))
}

# Verify spacing before STL, lagged calculations or Fourier transforms.
.thermal_month_dates <- function(dates, values) {
  if (!inherits(dates, "Date") || !is.numeric(values) || !is.null(dim(values)) ||
      length(values) != length(dates) || length(dates) == 0L ||
      any(!is.finite(dates)) || any(!is.finite(values))) {
    stop("Supply valid Date values and one finite numeric value per month.")
  }
  month_number <- as.integer(format(dates, "%Y")) * 12L +
    as.integer(format(dates, "%m"))
  if (any(diff(month_number) != 1L)) {
    stop("Dates must be consecutive calendar months in chronological order.")
  }
  as.Date(format(dates, "%Y-%m-15"))
}

# Input is a complete monthly series. STL is fit once across the full record.
# Only complete windows are returned, dated to the 15th of the last month.
# TAC is dimensionless; variance is in squared input-temperature units.
thermal_indicators <- function(dates, temperature, window_months = 120L) {
  dates <- .thermal_month_dates(dates, temperature)
  n <- length(dates)
  if (!is.numeric(window_months) || length(window_months) != 1L ||
      !is.finite(window_months) || window_months != floor(window_months) ||
      window_months < 2L || window_months > n || n <= 24L) {
    stop("STL requires more than 24 months, and window_months must be an integer from 2 to the series length.")
  }

  start <- as.integer(c(format(dates[1L], "%Y"), format(dates[1L], "%m")))
  series <- stats::ts(temperature, start = start, frequency = 12)
  if (all(temperature == temperature[1L])) {
    remainder <- numeric(n)
  } else {
    fit <- stats::stl(series, s.window = 13, t.window = 24, l.window = 13)
    remainder <- as.numeric(fit$time.series[, "remainder"])
  }
  ends <- seq.int(window_months, n)
  values <- vapply(ends, function(last) {
    x <- remainder[seq.int(last - window_months + 1L, last)]
    variance <- stats::var(x)
    tac <- if (variance == 0) NA_real_ else stats::acf(x, lag.max = 1L, plot = FALSE)$acf[2L]
    c(tac = tac, variance = variance)
  }, numeric(2L))
  data.frame(date = dates[ends], tac = unname(values[1L, ]),
             variance = unname(values[2L, ]))
}

# Test one already-computed monthly indicator over one supplied period.
# For a network trend, first average site-level indicators at each month.
# Set the R random seed before calling for a repeatable Monte Carlo result.
# The returned P value is two-sided and unadjusted; any multiplicity
# correction is applied across the complete family of tests outside this call.
indicator_trend <- function(dates, indicator, n_surrogates = 9999L) {
  dates <- .thermal_month_dates(dates, indicator)
  n <- length(indicator)
  if (n < 3L || all(indicator == indicator[1L])) {
    stop("Trend inference requires at least three months and a nonconstant indicator.")
  }
  if (!is.numeric(n_surrogates) || length(n_surrogates) != 1L ||
      !is.finite(n_surrogates) || n_surrogates != floor(n_surrogates) ||
      n_surrogates < 1L || n_surrogates > .Machine$integer.max) {
    stop("n_surrogates must be a positive integer.")
  }
  month <- seq_len(n)
  tau <- stats::cor(month, indicator, method = "kendall")
  slopes <- lapply(seq_len(n - 1L), function(i) {
    j <- seq.int(i + 1L, n)
    (indicator[j] - indicator[i]) / (j - i)
  })
  slope_per_decade <- 120 * stats::median(unlist(slopes, use.names = FALSE))

  spectrum <- stats::fft(indicator)
  positive <- seq_len((n - 1L) %/% 2L) + 1L
  negative <- n - positive + 2L
  amplitude <- Mod(spectrum[positive])
  exceedances <- 0L
  for (i in seq_len(n_surrogates)) {
    # Keep the DC component and (for even n) Nyquist component unchanged.
    phase <- stats::runif(length(positive), min = 0, max = 2 * pi)
    spectrum[positive] <- amplitude * exp(1i * phase)
    spectrum[negative] <- Conj(spectrum[positive])
    surrogate <- Re(stats::fft(spectrum, inverse = TRUE)) / n
    surrogate_tau <- stats::cor(month, surrogate, method = "kendall")
    exceedances <- exceedances + (abs(surrogate_tau) >= abs(tau))
  }
  data.frame(start = dates[1L], end = dates[n], n_months = n,
             kendall_tau = tau, sen_slope_per_decade = slope_per_decade,
             p_surrogate = (1 + exceedances) / (1 + n_surrogates))
}
