# Run from the repository root. All temperatures are generated in memory.
source("R/warming_rates.R")
source("R/seasonal_contrasts.R")
source("R/thermal_autocorrelation.R")

set.seed(12)
dates <- seq(as.Date("1981-01-01"), as.Date("2022-12-31"), by = "day")
dates <- dates[format(dates, "%m-%d") != "02-29"]
depth_m <- c(0, 0.5, 1, 2, 3, 5, 7.5, 10)
t <- seq_along(dates) - 1L
weather <- as.numeric(arima.sim(model = list(ar = 0.85), n = length(t)))
temperature <- vapply(depth_m, function(z) {
  annual_cycle <- cos(2 * pi * (t - 200 - 8 * z) / 365)
  -2 + 0.02 * t / 365 + exp(-z / 4) * (8 * annual_cycle + weather)
}, numeric(length(t)))

# Full-year and seasonal rates (deg C/decade) and changes (deg C).
for (limit in c(3, 10)) {
  daily <- depth_weighted_temperature(temperature, depth_m, max_depth_m = limit)
  means <- annual_seasonal_means(dates, daily)
  summary_by_season <- seasonal_summary(means, 1981, 2022)
  cat(sprintf("\nOne synthetic borehole, depth 0-%g m\n", limit))
  print(summary_by_season, row.names = FALSE)
}

# Contrast earlier and later annual warming rates at 0-10 m.
daily_10m <- depth_weighted_temperature(temperature, depth_m, max_depth_m = 10)
annual <- subset(annual_seasonal_means(dates, daily_10m), season == "Annual")
print(c(early_rate = warming_rate(annual$year, annual$temperature, 1981, 2000),
        late_rate = warming_rate(annual$year, annual$temperature, 2000, 2022),
        change_c = temperature_change(annual$year, annual$temperature)))

# The annual thermal range in deg C uses the warmest and coldest monthly means.
monthly <- monthly_temperature(dates, daily_10m)
yearly_range <- annual_thermal_range(monthly$date, monthly$temperature)
print(head(yearly_range, 3))
print(c(range_change_per_decade = warming_rate(yearly_range$year, yearly_range$range)))

# In a network, supply unrounded, paired seasonal slopes for the same interval.
# These four invented pairs illustrate the comparison independently of the site above.
example_sites <- data.frame(site = paste0("Example-", 1:4),
                            winter = c(0.12, 0.21, 0.16, 0.24),
                            summer = c(0.08, 0.18, 0.11, 0.17))
print(winter_summer_contrast(example_sites))

# Monthly lag-1 TAC and sample variance for the synthetic 0-10 m series.
indicators <- thermal_indicators(monthly$date, monthly$temperature)
print(head(indicators, 3))
# The quick demo uses 199 surrogates. The study used 9,999 per test.
set.seed(47)
print(indicator_trend(indicators$date, indicators$tac, n_surrogates = 199))
