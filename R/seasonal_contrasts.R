# Annual ground-temperature extremes and the paired winter-summer comparison.

# For one borehole and depth interval, summarize each complete calendar year.
# Supply monthly mean temperatures in degrees Celsius and one Date per month
# (for example, from monthly_temperature()). All 12 months must be present.
annual_thermal_range <- function(month_dates, temperature) {
  if (!inherits(month_dates, "Date") || !length(month_dates) ||
      any(!is.finite(month_dates)) || !is.numeric(temperature) ||
      !is.null(dim(temperature)) || length(temperature) != length(month_dates) ||
      any(!is.finite(temperature))) {
    stop("Supply one valid Date and one finite monthly mean temperature per month.")
  }
  year <- as.integer(format(month_dates, "%Y"))
  if (anyDuplicated(format(month_dates, "%Y-%m")) || any(table(year) != 12L)) {
    stop("Every calendar year must have one mean temperature for each of its 12 months.")
  }
  values <- split(temperature, year)
  minimum <- unname(vapply(values, min, numeric(1)))
  maximum <- unname(vapply(values, max, numeric(1)))
  data.frame(year = as.integer(names(values)), minimum = minimum,
             maximum = maximum, range = maximum - minimum)
}

# Compare seasonal OLS slopes (degrees Celsius per decade) across boreholes.
# Input columns: site, winter and summer. Each row is one complete pair from
# the same borehole, depth interval and fitting period. Use unrounded slopes.
# Each borehole has equal weight. The two-sided 95% paired t interval uses
# the standard error of the within-site differences and n - 1 degrees of
# freedom. With one pair, both limits are NA; with identical differences,
# the formula produces a zero-width interval. The percentage uses the two
# across-site means, and is NA when the mean summer rate is zero.
winter_summer_contrast <- function(site_rates) {
  required <- c("site", "winter", "summer")
  if (!is.data.frame(site_rates) || !all(required %in% names(site_rates)) ||
      !nrow(site_rates)) {
    stop("Supply a nonempty data frame with site, winter and summer columns.")
  }
  site <- site_rates$site
  if (!is.atomic(site) || !is.null(dim(site)) || anyNA(site) ||
      any(!nzchar(trimws(as.character(site)))) || anyDuplicated(site)) {
    stop("Supply one distinct, nonmissing site identifier per row.")
  }
  winter <- site_rates$winter
  summer <- site_rates$summer
  if (!is.numeric(winter) || !is.numeric(summer) || !is.null(dim(winter)) ||
      !is.null(dim(summer)) || any(!is.finite(winter)) || any(!is.finite(summer))) {
    stop("Each site needs a finite winter rate and a finite summer rate.")
  }
  n <- nrow(site_rates)
  delta <- winter - summer
  mean_difference <- mean(delta)
  margin <- if (n >= 2L) {
    stats::qt(0.975, df = n - 1L) * stats::sd(delta) / sqrt(n)
  } else {
    NA_real_
  }
  mean_winter <- mean(winter)
  mean_summer <- mean(summer)
  percent <- if (mean_summer == 0) NA_real_ else 100 * (mean_winter - mean_summer) / mean_summer
  data.frame(n_pairs = n, mean_winter = mean_winter, mean_summer = mean_summer,
             mean_difference = mean_difference, ci_lower = mean_difference - margin,
             ci_upper = mean_difference + margin, percent_difference = percent)
}
