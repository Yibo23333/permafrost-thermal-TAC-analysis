# Ground-temperature warming rates for one borehole at a time (base R).
# Temperatures are in degrees Celsius; grid depths are in metres below ground.

# Average each temperature profile over its sampled nodes from the surface to
# max_depth_m. Rows are dates (or years); columns match the ordered depth grid.
# As in the study, when the limit falls between nodes, use the deepest node at
# or above that limit. No temperature is extrapolated to the requested limit.
depth_weighted_temperature <- function(temperature, depth_m, max_depth_m) {
  if (is.data.frame(temperature)) temperature <- as.matrix(temperature)
  if (!is.matrix(temperature) || !is.numeric(temperature) ||
      nrow(temperature) == 0L || ncol(temperature) != length(depth_m)) {
    stop("Supply a numeric temperature matrix with one column per depth.")
  }
  if (!is.numeric(depth_m) || length(depth_m) < 2L || any(!is.finite(depth_m)) ||
      depth_m[1L] != 0 || any(diff(depth_m) <= 0)) {
    stop("Depths must start at 0 m and increase strictly.")
  }
  if (!is.numeric(max_depth_m) || length(max_depth_m) != 1L ||
      !is.finite(max_depth_m) || max_depth_m <= 0 || max_depth_m > max(depth_m)) {
    stop("Choose a positive depth limit within the supplied profile.")
  }

  selected <- depth_m <= max_depth_m
  if (sum(selected) < 2L) stop("The selected interval needs at least two depth nodes.")
  profiles <- temperature[, selected, drop = FALSE]
  if (any(!is.finite(profiles))) stop("Selected depth profiles must contain finite temperatures.")

  # Each adjacent interval contributes half its thickness to each endpoint.
  thickness <- diff(depth_m[selected])
  weights <- (c(thickness, 0) + c(0, thickness)) / (2 * sum(thickness))
  as.numeric(profiles %*% weights)
}

# Aggregate a complete reconstructed daily series before selecting trend periods.
# Calendar-year means use 365 days; 29 February is omitted, as in the source
# reconstructions. December belongs to the following winter. In the first year
# of the input archive (1981 for the study), retain January-February alone.
# December of the final year contributes to its annual mean only.
annual_seasonal_means <- function(date, temperature) {
  if (is.character(date)) date <- as.Date(date, format = "%Y-%m-%d")
  if (!inherits(date, "Date") || anyNA(date) || anyDuplicated(date) ||
      length(date) == 0L || !is.numeric(temperature) || !is.null(dim(temperature)) ||
      length(date) != length(temperature)) {
    stop("Supply one temperature per unique calendar date for one borehole and interval.")
  }
  keep <- format(date, "%m-%d") != "02-29"
  date <- date[keep]
  temperature <- temperature[keep]
  if (!length(date) || any(!is.finite(temperature))) {
    stop("Daily temperatures must be finite on the 365-day study calendar.")
  }
  year <- as.integer(format(date, "%Y"))
  month <- as.integer(format(date, "%m"))
  years <- seq.int(min(year), max(year))
  if (any(tabulate(match(year, years), nbins = length(years)) != 365L)) {
    stop("Supply complete consecutive calendar years of reconstructed daily temperatures.")
  }

  season_names <- c("Annual", "Winter", "Spring", "Summer", "Autumn")
  by_month <- c("Winter", "Winter", rep("Spring", 3), rep("Summer", 3),
                rep("Autumn", 3), "Winter")
  annual <- data.frame(year = year, season = "Annual", temperature = temperature)
  seasonal <- data.frame(year = year + (month == 12L), season = by_month[month],
                         temperature = temperature)
  values <- rbind(annual, seasonal[seasonal$year <= max(years), ])
  values$season <- factor(values$season, levels = season_names)
  totals <- stats::aggregate(
    cbind(temperature = values$temperature, n_days = rep(1L, nrow(values))),
    by = values[c("year", "season")], FUN = sum
  )
  totals$temperature <- totals$temperature / totals$n_days
  result <- totals[order(totals$year, totals$season), ]
  rownames(result) <- NULL
  result
}

.check_warming_series <- function(year, temperature) {
  if (!is.numeric(year) || !is.null(dim(year)) || !length(year) ||
      any(!is.finite(year)) || any(year != floor(year)) ||
      !is.numeric(temperature) || !is.null(dim(temperature)) ||
      length(year) != length(temperature) || anyDuplicated(year)) {
    stop("Supply one numeric temperature per distinct integer year.")
  }
  invisible(NULL)
}

# Calculate the OLS warming rate (degrees Celsius per decade) from one
# annual or seasonal mean per year. Both endpoints are inclusive. Use the
# same function for a full period, each subperiod, or a 10-year moving window.
# At least 10 years with finite temperatures are required. A missing annual
# mean is omitted; the regression uses actual calendar years as its predictor.
warming_rate <- function(year, temperature, start_year = min(year), end_year = max(year)) {
  .check_warming_series(year, temperature)
  if (!is.numeric(start_year) || !is.numeric(end_year) || length(start_year) != 1L ||
      length(end_year) != 1L || any(!is.finite(c(start_year, end_year))) ||
      start_year != floor(start_year) || end_year != floor(end_year) ||
      start_year > end_year) {
    stop("Supply integer start and end years in chronological order.")
  }
  keep <- year >= start_year & year <= end_year & is.finite(temperature)
  if (sum(keep) < 10L) stop("At least 10 annual or seasonal means are required.")
  sample <- data.frame(year = year[keep], temperature = temperature[keep])
  fit <- stats::lm(temperature ~ year, data = sample)
  unname(stats::coef(fit)[["year"]] * 10)
}

# Temperature change (degrees Celsius) from period means at one borehole and
# depth interval. Each year has equal weight. All years in both inclusive
# periods must be present and finite. Defaults give the study's annual change:
# mean(2018-2022) minus mean(1981-1985). The result retains the sign of change.
temperature_change <- function(year, temperature, early_period = c(1981, 1985),
                               late_period = c(2018, 2022)) {
  .check_warming_series(year, temperature)
  period_mean <- function(period) {
    if (!is.numeric(period) || length(period) != 2L || any(!is.finite(period)) ||
        any(period != floor(period)) || period[1] > period[2]) {
      stop("Supply an inclusive pair of integer years for each period.")
    }
    selected <- year >= period[1] & year <= period[2]
    if (sum(selected) != diff(period) + 1L || any(!is.finite(temperature[selected]))) {
      stop("Every year in each averaging period needs one finite temperature.")
    }
    mean(temperature[selected])
  }
  period_mean(late_period) - period_mean(early_period)
}

# Summarize one borehole and one depth interval, using the full output of
# annual_seasonal_means(). Aggregate daily temperatures before subsetting by
# year, so that the December preceding each winter is available if recorded.
# rate_c_per_decade is the OLS slope x 10. change_c is the mean of the final
# five yearly values minus the mean of the first five for the selected group.
# The study reports the annual value of change_c; the seasonal values here
# apply the same contrast to the corresponding season. The within-borehole
# winter-minus-summer rate is the Winter rate minus the Summer rate (degrees
# Celsius per decade). Across boreholes, the paper expresses the relative
# contrast as 100 * (mean(winter rates) - mean(summer rates)) / mean(summer rates).
seasonal_summary <- function(means, start_year = min(means$year),
                             end_year = max(means$year)) {
  required <- c("year", "season", "temperature")
  if (!is.data.frame(means) || !all(required %in% names(means))) {
    stop("Supply the year, season and temperature columns from annual_seasonal_means().")
  }
  groups <- c("Annual", "Winter", "Spring", "Summer", "Autumn")
  if (anyNA(means$season) || !setequal(unique(as.character(means$season)), groups)) {
    stop("Supply one annual series and all four seasonal series for one depth interval.")
  }
  result <- lapply(groups, function(group) {
    series <- means[means$season == group, ]
    rate <- warming_rate(series$year, series$temperature, start_year, end_year)
    keep <- series$year >= start_year & series$year <= end_year & is.finite(series$temperature)
    change <- temperature_change(series$year, series$temperature,
                                 c(start_year, start_year + 4L),
                                 c(end_year - 4L, end_year))
    data.frame(season = group, start_year = start_year, end_year = end_year,
               n_years = sum(keep), mean_temperature_c = mean(series$temperature[keep]),
               rate_c_per_decade = rate, change_c = change)
  })
  do.call(rbind, result)
}
