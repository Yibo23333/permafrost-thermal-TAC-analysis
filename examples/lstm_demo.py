"""Train one depth-conditioned LSTM for one synthetic borehole on CUDA or CPU.

Run from the project root with: python examples/lstm_demo.py
All inputs and targets are generated in memory. The toy temperature generator
stands in for calibrated GIPL2 output; no GIPL2 solver or calibration is run.
PyTorch uses CUDA when available and otherwise runs on the CPU.
The fine-tuning validation block selects a checkpoint; its reported RMSE is
a synthetic validation diagnostic, not an independent test score.
"""

from copy import deepcopy
from math import sqrt

import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset


WINDOW = 365


def synthetic_temperatures(air, snow, depths):
    """Toy ground temperatures with an attenuated, delayed seasonal cycle at depth."""
    surface = air + 0.7 * np.maximum(-air, 0) * (1 - np.exp(-3 * snow))
    rate = 1 - np.exp(-1 / (4 + 30 * depths))
    temperature = np.empty((len(air), len(depths)), dtype=np.float32)
    temperature[0] = surface.mean()
    for t in range(1, len(air)):
        previous = temperature[t - 1]
        temperature[t] = previous + rate * (surface[t - 1] - previous)
    return temperature


def predictors(air, snow, day_of_year, grid_depths):
    """Min–max scale depth, day of year, air temperature and snow depth per site."""
    values = np.empty((len(air), len(grid_depths), 4), dtype=np.float32)
    values[:, :, 0] = grid_depths
    values[:, :, 1] = day_of_year[:, None]
    values[:, :, 2] = air[:, None]
    values[:, :, 3] = snow[:, None]
    # Historical reconstruction uses known forcing across the input period.
    # Ground-temperature targets are never used to scale inputs.
    low = values.min(axis=(0, 1))
    span = values.max(axis=(0, 1)) - low
    return (values - low) / np.where(span == 0, 1, span)


def windows(features, days, depth_indices):
    """Return [date × depth, 365, 4]; predicting day t uses days t-365,...,t-1."""
    if any(t < WINDOW or t >= len(features) for t in days):
        raise ValueError("Target dates need 365 preceding days of forcing.")
    return torch.from_numpy(np.stack([
        features[t - WINDOW:t, depth] for t in days for depth in depth_indices
    ]))


def samples(features, days, depth_indices, targets, shuffle=False):
    # The target columns have the same order as depth_indices. For observations
    # these are sensor columns, even when mapped to nearby model grid depths.
    x = windows(features, days, depth_indices)
    y = torch.as_tensor(targets[days].reshape(-1), dtype=torch.float32)
    return DataLoader(TensorDataset(x, y), batch_size=32, shuffle=shuffle)


def split_observation_dates(days):
    days = np.sort(np.unique(days))
    edge = int(0.4 * len(days))
    if edge == 0 or 2 * edge >= len(days):
        raise ValueError("Too few distinct dates for the chronological split.")
    return np.concatenate([days[:edge], days[-edge:]]), days[edge:-edge]


class BoreholeLSTM(nn.Module):
    def __init__(self):
        super().__init__()
        self.lstm = nn.LSTM(4, 64, num_layers=2, batch_first=True, dropout=0.1)
        self.readout = nn.Linear(64, 1)

    def forward(self, x):
        sequence, _ = self.lstm(x)
        return self.readout(sequence[:, -1]).squeeze(-1)


def fit_stage(model, train, validation, *, epochs, learning_rate, select_best):
    device = next(model.parameters()).device
    optimizer = torch.optim.Adam(model.parameters(), lr=learning_rate)
    loss_fn = nn.MSELoss()
    best_mse = float("inf")
    for epoch in range(1, epochs + 1):
        model.train()
        for x, y in train:
            x, y = x.to(device), y.to(device)
            optimizer.zero_grad()
            loss_fn(model(x), y).backward()
            optimizer.step()

        model.eval()
        with torch.no_grad():
            squared_error = torch.zeros((), device=device, dtype=torch.float64)
            for x, y in validation:
                error = model(x.to(device)) - y.to(device)
                squared_error += error.square().sum()
        mse = squared_error.item() / len(validation.dataset)
        print(f"  epoch {epoch}: synthetic validation RMSE {sqrt(mse):.3f} deg C")
        if select_best and mse < best_mse:
            best_mse = mse
            best_state = deepcopy(model.state_dict())
            best_epoch = epoch
    if select_best:
        model.load_state_dict(best_state)
        print(f"  restored fine-tuning checkpoint from epoch {best_epoch}")


def main():
    rng = np.random.default_rng(7)
    torch.manual_seed(7)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type == "cpu":
        torch.set_num_threads(1)
    print(f"Training device: {device}")
    # One year supplies the initial 365-day history, leaving five target years.
    n_days = 6 * WINDOW
    day_of_year = np.arange(n_days) % WINDOW + 1
    season = np.sin(2 * np.pi * (day_of_year - 105) / WINDOW)
    air = -3 + 11 * season + rng.normal(0, 1.4, n_days)
    snow = 0.45 * np.maximum(-season, 0)
    grid_depths = np.array([0.0, 0.5, 2.0, 6.0])
    sensor_depths = np.array([0.48, 2.05, 6.0])
    nearest = np.abs(sensor_depths[:, None] - grid_depths[None, :]).argmin(axis=1)
    features = predictors(air, snow, day_of_year, grid_depths)
    simulated = synthetic_temperatures(air, snow, grid_depths)
    observed = synthetic_temperatures(air, snow, sensor_depths)
    observed += 0.6 + rng.normal(0, 0.15, observed.shape)

    model = BoreholeLSTM().to(device)
    grid_indices = np.arange(len(grid_depths))
    # Split dates first so all depths on a date enter the same subset.
    eligible_dates = np.arange(WINDOW, n_days)
    pre_dates = rng.choice(eligible_dates, size=2 * 365, replace=False)
    pre_train, pre_val = np.split(pre_dates, [len(pre_dates) * 60 // 100])
    print(f"Synthetic pretraining: {len(pre_train)} training dates, "
          f"{len(pre_val)} validation dates")
    fit_stage(model, samples(features, pre_train, grid_indices, simulated, True),
              samples(features, pre_val, grid_indices, simulated),
              epochs=15, learning_rate=0.001, select_best=False)

    # Every fifth day gives 365 distinct dates. The middle 73 sample all seasons.
    obs_dates = eligible_dates[::5]
    obs_train, obs_val = split_observation_dates(obs_dates)
    print(f"Synthetic fine-tuning: {len(obs_train)} training dates from the two ends, "
          f"{len(obs_val)} validation dates in the middle")
    fit_stage(model, samples(features, obs_train, nearest, observed, True),
              samples(features, obs_val, nearest, observed),
              epochs=30, learning_rate=0.0001, select_best=True)

    # Reuse the same weights at every grid depth for the last example day.
    model.eval()
    with torch.no_grad():
        inputs = windows(features, [n_days - 1], grid_indices)
        profile = model(inputs.to(device)).cpu()
    print("Final synthetic daily profile")
    for depth, temperature in zip(grid_depths, profile.tolist()):
        print(f"  {depth:4.1f} m   {temperature:6.2f} deg C")


if __name__ == "__main__":
    main()
