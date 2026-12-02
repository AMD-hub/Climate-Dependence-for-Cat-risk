from __future__ import annotations
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

def read_climate_index(
    file: str,
    missing_value: float = -99.990,
) -> xr.DataArray:
    """Read and Convert a wide-format annual climate index table into a monthly DataArray."""

    data = pd.read_csv(file, sep=r"\s+")
    months = [ 
        "Jan", "Feb", "Mar", "Apr", "May", "Jun",
        "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"
    ]
    # Replace missing-value codes
    monthly_data = data[months].replace(missing_value, np.nan)
    
    # Convert annual rows into a monthly time series
    values = monthly_data.to_numpy().ravel()


    time = pd.date_range(
        start=f"{data['Year'].iloc[0]}-01-01",
        periods=len(values),
        freq="MS",
    )

    return xr.DataArray(
        values,
        coords={"time": time},
        dims=["time"],
        name="climate_index",
    )

# Area-weighted spatial averages
def regional_mean(data):
    weights = np.cos(np.deg2rad(data.latitude))
    return data.weighted(weights).mean(
        dim=["latitude", "longitude"]
    )

# Monthly anomalies, using a common reference period
def monthly_anomaly(series):
    climatology = series.sel(
        time=slice("1982-01", "2005-12")
    ).groupby("time.month").mean("time")

    return series.groupby("time.month") - climatology

# Seasonal averaging over selected months (default: June-November)
def seasonal_averaging(ds, months, time_dim="time", require_full=False):
    """
    ds           : xr.Dataset with a datetime-like `time_dim` coordinate
    months       : dict {var_name: iterable of month numbers (1-12)}
    require_full : if True, a season-year is NaN unless every month of the
                   season has a valid value (assumes monthly data)
    Returns a Dataset with a `year` dimension.
    """
    out = {}
    for name, da in ds.data_vars.items():
        m = list(months[name])

        month = da[time_dim].dt.month
        year = da[time_dim].dt.year
        if m[0] > m[-1]:                 # season wraps the new year, e.g. [12, 1, 2]
            year = year + (month >= m[0])  # Dec is assigned to the following year
        year = year.rename("year")

        in_season = month.isin(m)
        sub = da.sel({time_dim: in_season})
        season_year = year.sel({time_dim: in_season})

        seasonal = sub.groupby(season_year).mean(skipna=True)

        if require_full:
            n_valid = sub.notnull().groupby(season_year).sum()
            seasonal = seasonal.where(n_valid == len(m))

        out[name] = seasonal

    return xr.Dataset(out)


def plot_hurricane_counts_and_indices(
    data: pd.DataFrame,
    indices: list[str],
    climate_axis_label: str,
    title: str,
    filename: str,
    RESPONSE: str ,
    MOVING_AVERAGE_WINDOW: int
) -> None:
    """Plot annual hurricane counts and selected climate indices."""
    moving_average = data[[RESPONSE, *indices]].rolling(
        window=MOVING_AVERAGE_WINDOW
    ).mean()

    fig, count_ax = plt.subplots(figsize=(14, 6))

    bars = count_ax.bar(
        data.index,
        data[RESPONSE],
        color="tab:blue",
        alpha=0.35,
        width=0.8,
        label="Hurricanes",
    )
    hurricane_average, = count_ax.plot(
        data.index,
        moving_average[RESPONSE],
        color="tab:blue",
        linewidth=2.8,
        label=f"Hurricanes MA({MOVING_AVERAGE_WINDOW})",
    )

    count_ax.set_xlabel("Season")
    count_ax.set_ylabel("Number of hurricanes")
    count_ax.grid(axis="y", alpha=0.25)

    climate_ax = count_ax.twinx()
    climate_colors = ["tab:orange", "tab:green", "tab:red", "tab:purple"]
    handles = [bars, hurricane_average]

    for position, variable in enumerate(indices):
        color = climate_colors[position % len(climate_colors)]
        annual_line, = climate_ax.plot(
            data.index,
            data[variable],
            color=color,
            linewidth=1.4,
            alpha=0.45,
            label=variable,
        )
        average_line, = climate_ax.plot(
            data.index,
            moving_average[variable],
            color=color,
            linewidth=2.8,
            label=f"{variable} MA({MOVING_AVERAGE_WINDOW})",
        )
        handles.extend([annual_line, average_line])

    climate_ax.set_ylabel(climate_axis_label)
    count_ax.set_title(title)
    count_ax.legend(handles=handles, loc="upper left", ncol=2, frameon=True)

    fig.tight_layout()
    fig.savefig(filename, dpi=300, bbox_inches="tight")
    plt.show()