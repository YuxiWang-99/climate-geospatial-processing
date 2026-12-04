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


def save_netcdf(data, output):
    path = Path(output)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = data.to_dataset() if isinstance(data, xr.DataArray) else data
    encoding = {name: {"zlib": True, "complevel": 4} for name in ds.data_vars}
    ds.to_netcdf(path, engine="netcdf4", encoding=encoding)


def anomalies(reference, target, frequency, start, end, relative=False, minimum_baseline=None):
    check_grid(reference, target)
    check_units(reference, target)
    validate_frequency(reference, frequency)
    validate_frequency(target, frequency)
    if start > end:
        raise ValueError("Invalid baseline years")
    baseline = reference.where((reference.time.dt.year >= start) &
                               (reference.time.dt.year <= end), drop=True)
    expected = (end - start + 1) * (12 if frequency == "monthly" else 1)
    if baseline.sizes["time"] != expected:
        raise ValueError("The complete reference period is required")
    if frequency == "monthly":
        climatology = baseline.groupby("time.month").mean("time", skipna=False)
        matched = climatology.sel(month=target.time.dt.month).drop_vars("month")
    else:
        climatology = baseline.mean("time", skipna=False)
        matched = climatology
    change = target - matched
    units = reference.attrs["units"]
    if relative:
        if minimum_baseline is None or not np.isfinite(minimum_baseline) or minimum_baseline <= 0:
            raise ValueError("Relative anomalies require a positive --minimum-baseline")
        change = 100 * change / matched.where(matched >= minimum_baseline)
        units = "%"
    change.attrs = {"units": units, "long_name": f"{'Relative' if relative else 'Absolute'} climate anomaly"}
    climatology.attrs = {"units": reference.attrs["units"], "long_name": "Reference-period climatology"}
    return xr.Dataset({target.name: change, "reference_climatology": climatology},
                      attrs={"baseline_start": start, "baseline_end": end,
                             "frequency": frequency, "anomaly_type": "relative" if relative else "absolute"})


def main():
    parser = argparse.ArgumentParser(description="Calculate climate anomalies against a historical baseline.")
    parser.add_argument("--reference", nargs="+", required=True)
    parser.add_argument("--target", nargs="+", required=True)
    parser.add_argument("--variable", required=True)
    parser.add_argument("--frequency", choices=["monthly", "annual"], default="annual")
    parser.add_argument("--baseline", nargs=2, type=int, default=[1995, 2014], metavar=("START", "END"))
    parser.add_argument("--relative", action="store_true")
    parser.add_argument("--minimum-baseline", type=float)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    datasets = []
    try:
        reference = open_series(args.reference, args.variable, datasets)
        target = open_series(args.target, args.variable, datasets)
        result = anomalies(reference, target, args.frequency, *args.baseline,
                           args.relative, args.minimum_baseline)
        save_netcdf(result, args.output)

    finally:
        for ds in datasets:
            ds.close()


if __name__ == "__main__":
    main()
