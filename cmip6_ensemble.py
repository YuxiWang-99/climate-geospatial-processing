import argparse
from pathlib import Path

import numpy as np
import xarray as xr


def open_series(paths, variable, datasets):
    arrays = []
    for path in paths:
        ds = xr.open_dataset(
            path, decode_times=xr.coders.CFDatetimeCoder(use_cftime=True),
            chunks="auto")
        datasets.append(ds)
        da = ds[variable]
        if "time" not in da.dims or not da.sizes["time"]:
            raise ValueError(f"Missing or empty time dimension: {path}")
        da = da.drop_vars([c for c in da.coords if c != "time"
                           and "time" in da[c].dims])
        da = da.where(np.isfinite(da))
        if arrays:
            check_grid(arrays[0], da)
            check_units(arrays[0], da)
            if arrays[0].time.dt.calendar != da.time.dt.calendar:
                raise ValueError("Mixed calendars in one time series")
        arrays.append(da)
    if not arrays:
        raise ValueError("No input files")
    data = xr.concat(arrays, dim="time", coords="minimal", compat="equals",
                     join="exact").sortby("time")
    if not data.indexes["time"].is_unique:
        raise ValueError("Duplicate timestamps")
    return data

def check_grid(a, b):
    x, y = a.isel(time=0, drop=True), b.isel(time=0, drop=True)
    if dict(x.sizes) != dict(y.sizes) or set(x.coords) != set(y.coords):
        raise ValueError("Spatial dimensions or coordinates differ")
    for name in x.coords:
        if not x[name].equals(y[name]):
            raise ValueError(f"Coordinate mismatch: {name}")


def check_units(a, b):
    if not a.attrs.get("units") or a.attrs.get("units") != b.attrs.get("units"):
        raise ValueError("Input units must be present and identical")


def validate_frequency(da, frequency):
    dates = da.time.values
    if frequency == "daily":
        days = [d.replace(hour=0, minute=0, second=0, microsecond=0) for d in dates]
        if any((b - a).days != 1 for a, b in zip(days[:-1], days[1:])):
            raise ValueError("Expected one observation per consecutive day")
    else:
        year = da.time.dt.year.values
        month = da.time.dt.month.values
        keys = year * 12 + month if frequency == "monthly" else year
        if np.any(np.diff(keys) != 1):
            raise ValueError(f"Expected one observation per consecutive {frequency} period")


def calendar_labels(da, frequency):
    import cftime

    validate_frequency(da, frequency)
    if frequency not in ("monthly", "annual"):
        raise ValueError("Ensemble labels require monthly or annual data")
    months = da.time.dt.month.values if frequency == "monthly" else np.ones(da.sizes["time"], dtype=int)
    dates = [cftime.DatetimeProlepticGregorian(int(y), int(m), 1)
             for y, m in zip(da.time.dt.year.values, months)]
    result = da.assign_coords(time=dates)
    result.time.attrs["long_name"] = "Common calendar period label, not original model timestamp"
    return result


def save_netcdf(data, output):
    path = Path(output)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = data.to_dataset() if isinstance(data, xr.DataArray) else data
    encoding = {name: {"zlib": True, "complevel": 4} for name in ds.data_vars}
    ds.to_netcdf(path, engine="netcdf4", encoding=encoding)


def ensemble(models, variable, frequency, datasets, minimum_models=None):
    names = list(models)
    if len(names) < 2:
        raise ValueError("At least two distinct models are required")
    minimum = len(names) if minimum_models is None else minimum_models
    if not 2 <= minimum <= len(names):
        raise ValueError("Invalid minimum model count")

    arrays = []
    calendars = []
    for name, path in models.items():
        da = open_series([path], variable, datasets)
        calendars.append(f"{name}: {da.time.dt.calendar}")
        if arrays:
            check_grid(arrays[0], da)
            check_units(arrays[0], da)
        arrays.append(calendar_labels(da, frequency))
    data = xr.concat(arrays, dim=xr.IndexVariable("model", names),
                     join="exact", coords="minimal", compat="equals")
    count = data.count("model")
    keep = count >= minimum
    units = arrays[0].attrs["units"]
    result = xr.Dataset({
        variable: data.mean("model", skipna=True).where(keep),
        "model_std": data.std("model", skipna=True, ddof=1).where(keep),
        "model_min": data.min("model", skipna=True).where(keep),
        "model_max": data.max("model", skipna=True).where(keep),
        "n_models": count.astype("int32")
    })
    for key in (variable, "model_std", "model_min", "model_max"):
        result[key].attrs = {"units": units}
    result[variable].attrs["long_name"] = f"Equal-model-weight mean of {variable}"
    result["model_std"].attrs["long_name"] = "Sample standard deviation across models"
    result["n_models"].attrs = {"units": "1", "long_name": "Number of finite model values"}
    result.attrs = {"models": ", ".join(names), "source_calendars": "; ".join(calendars),
                    "minimum_models": minimum, "frequency": frequency,
                    "weighting": "Equal weight per model"}
    return result

def main():
    parser = argparse.ArgumentParser(description="Equal-weight CMIP6 ensemble on a common grid.")
    parser.add_argument("--model", action="append", required=True, metavar="NAME=FILE")
    parser.add_argument("--variable", required=True)
    parser.add_argument("--frequency", choices=["monthly", "annual"], default="annual")
    parser.add_argument("--minimum-models", type=int)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    models = {}
    for entry in args.model:
        name, sep, path = entry.partition("=")
        if not sep or not name or not path or name in models:
            parser.error("Use unique --model NAME=FILE entries")
        models[name] = path
    datasets = []
    try:
        result = ensemble(models, args.variable, args.frequency, datasets, args.minimum_models)
        save_netcdf(result, args.output)

    finally:
        for ds in datasets:
            ds.close()


if __name__ == "__main__":
    main()
