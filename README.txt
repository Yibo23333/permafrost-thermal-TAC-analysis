PERMAFROST THERMAL ANALYSIS

R functions for analysing borehole ground temperatures and a Python example for
reconstructing daily ground-temperature profiles with an LSTM. Both examples
generate synthetic data and can be run without downloading observations.

RUN THE EXAMPLES

From the repository root, run the R example in RStudio:

    source("examples/thermal_analysis_demo.R")

It uses base R. It prints annual and seasonal warming rates and temperature changes
for the 0–3 and 0–10 m intervals, an example winter–summer comparison, and monthly
thermal indicators with a trend test. To run the LSTM example in a Python
environment with NumPy and PyTorch:

    python -m pip install numpy torch
    python examples/lstm_demo.py

The example automatically uses a CUDA GPU when available to PyTorch and otherwise
runs on the CPU. It prints the selected device, validation RMSE in °C and the final
day's temperature profile.

WARMING RATES, TEMPERATURE CHANGE AND SEASONALITY

R/warming_rates.R operates on one borehole at a time. Supply dates and a numeric
temperature matrix in degrees Celsius with one row per date and one column per
depth. Supply depths in metres, starting at zero and increasing downwards.

- depth_weighted_temperature() weights the grid nodes by the spacing between
  neighbouring depths. For a 0–3 or 0–10 m interval, set max_depth_m to 3 or 10.
- annual_seasonal_means() forms annual and seasonal means from complete
  reconstructed daily series on a 365-day calendar. December belongs to the
  following winter. The first winter uses January and February when the preceding
  December falls outside the record. Aggregate the full record before selecting
  periods.
- warming_rate() estimates an ordinary least-squares slope in °C per decade for one
  annual or seasonal series. Period endpoints are inclusive. The R example uses
  1981–2022, 1981–2000 and 2000–2022.
- temperature_change() returns the mean annual temperature in 2018–2022 minus the
  mean in 1981–1985, in °C. seasonal_summary() reports OLS rates for the full year
  and each of the four seasons. Its change_c column gives the difference between
  the two period means for each season.

R/seasonal_contrasts.R provides two further summaries:

- annual_thermal_range() returns the warmest and coldest monthly mean in each full
  calendar year and their difference (°C). Use warming_rate() on each resulting
  annual series to obtain a trend per decade.
- winter_summer_contrast() accepts one paired winter and summer slope per borehole
  at a common depth interval. It returns the mean paired difference with a
  two-sided 95% t interval. The relative difference uses 100 × (mean winter slope −
  mean summer slope) / mean summer slope, calculated from the unrounded borehole
  rates.

THERMAL AUTOCORRELATION AND VARIANCE

R/thermal_autocorrelation.R takes one time series per borehole and depth interval.

- monthly_temperature() aggregates daily temperatures to monthly means.
  thermal_indicators() takes consecutive monthly means, removes seasonality and
  trend using STL, and calculates lag-1 temporal autocorrelation (TAC) and sample
  variance of the residuals in 120-month windows. Dates label the final month of
  each window. TAC is dimensionless and variance is in °C².
- indicator_trend() returns Kendall's tau, the Theil–Sen slope per decade and a
  two-sided Monte Carlo P value based on Fourier phase randomization. Set the R
  random seed before calling it for repeatable results. The default is 9,999
  surrogates. The example uses 199 for a quick run.
- For a network or regional comparison, compute the monthly indicators separately
  at each borehole first. Then average the indicators across boreholes by month
  within the same depth interval and select the period for the trend test. The P
  value returned by the function applies to one test.

LSTM RECONSTRUCTION DEMO

examples/lstm_demo.py trains one LSTM for a synthetic borehole and shares its
parameters across depths. Each prediction uses the target depth and the preceding
365 days of air temperature, snow depth and day of year. The first synthetic year
supplies the initial input history. The next five years supply the target dates for
both stages.

- Pretraining (15 epochs). A simple temperature model supplies daily profiles. The
  demo draws 730 distinct target dates at random, using 438 for training and 292
  for validation.
- Fine-tuning (30 epochs). Synthetic observations are sampled every five days,
  giving 365 distinct dates. The first 146 and last 146 dates are used for fitting.
  The middle 73 dates cover all seasons of the middle target year and are used to
  select the checkpoint with the lowest validation RMSE.

Within each stage, all depths on a date stay in the same subset. The two stages can
include the same calendar date with different targets.
