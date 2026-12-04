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


def aggregate(da, frequency, method, drop_incomplete=False, output_units=None):
    validate_frequency(da, frequency)
    if frequency not in ("daily", "monthly"):
        raise ValueError("Aggregation requires daily or monthly input")
    rule = "MS" if frequency == "daily" else "YS"
    ones = xr.ones_like(da.time, dtype=np.int16)
    counts = ones.resample(time=rule).sum()
    expected = counts.time.dt.days_in_month if frequency == "daily" else 12
    complete = counts == expected
    if not bool(complete.all()):
        if not drop_incomplete:
            raise ValueError("Incomplete month/year; use --drop-incomplete to omit it")
        print("Dropping incomplete calendar periods")
    days = ones.astype(float) if frequency == "daily" else da.time.dt.days_in_month.astype(float)
    valid = da.notnull().resample(time=rule).sum() == counts
    if method == "mean":
        result = (da * days).resample(time=rule).sum(skipna=False) / days.resample(time=rule).sum()
    elif method == "sum":
        result = da.resample(time=rule).sum(skipna=False)
    elif method in ("integrate-second", "integrate-day"):
        if not output_units:
            raise ValueError("Specify --output-units for integrated flux rates")
        factor = 86400 if method == "integrate-second" else 1
        result = (da * days * factor).resample(time=rule).sum(skipna=False)
    elif method == "max":
        result = da.resample(time=rule).max(skipna=False)
    elif method == "min":
        result = da.resample(time=rule).min(skipna=False)
    else:
        raise ValueError(f"Unsupported aggregation: {method}")
    result = result.where(valid).isel(time=np.flatnonzero(complete.values))
    if not result.sizes["time"]:
        raise ValueError("No complete calendar periods")
    result.attrs = {k: v for k, v in da.attrs.items()
                    if k not in ("actual_range", "valid_range", "valid_min", "valid_max", "cell_methods")}
    result.attrs["cell_methods"] = "time: " + ("sum" if method.startswith("integrate") else {"max": "maximum", "min": "minimum"}.get(method, method))
    result.attrs["aggregation"] = method
    result.attrs["source_calendar"] = da.time.dt.calendar
    if method.startswith("integrate"):
        result.attrs["units"] = output_units
        result.attrs.pop("standard_name", None)
    return result.rename(da.name)


def save_netcdf(data, output):
    path = Path(output)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = data.to_dataset() if isinstance(data, xr.DataArray) else data
    encoding = {name: {"zlib": True, "complevel": 4} for name in ds.data_vars}
    ds.to_netcdf(path, engine="netcdf4", encoding=encoding)


def save_geotiff(da, output, lat="lat", lon="lon", wrap=False):
    import rasterio
    from rasterio.transform import from_origin

    if set(da.dims) != {"time", lat, lon}:
        raise ValueError("GeoTIFF requires time and one-dimensional geographic lat/lon axes")
    for name, allowed in ((lat, {"latitude"}), (lon, {"longitude"})):
        if name not in da.coords or da[name].dims != (name,):
            raise ValueError("Curvilinear or unlabelled grids must be regridded first")
        if da[name].attrs.get("standard_name", next(iter(allowed))) not in allowed:
            raise ValueError(f"Not a geographic coordinate: {name}")
    if wrap:
        da = da.assign_coords({lon: (da[lon] + 180) % 360 - 180})
    da = da.sortby(lon).sortby(lat, ascending=False).transpose("time", lat, lon)
    x, y = da[lon].values, da[lat].values
    if len(x) < 2 or len(y) < 2 or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Insufficient or invalid coordinate values")
    dx, dy = float(x[1] - x[0]), float(y[0] - y[1])
    if dx <= 0 or dy <= 0 or not np.allclose(np.diff(x), dx, rtol=1e-4, atol=1e-7) or not np.allclose(-np.diff(y), dy, rtol=1e-4, atol=1e-7):
        raise ValueError("GeoTIFF requires a regular grid without duplicate coordinates")
    if np.min(y) < -90 or np.max(y) > 90 or x[-1] - x[0] + dx > 360 + 1e-5:
        raise ValueError("Invalid geographic extent")
    path = Path(output)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    transform = from_origin(x[0] - dx / 2, y[0] + dy / 2, dx, dy)
    with rasterio.open(path, "w", driver="GTiff", width=len(x), height=len(y),
                       count=da.sizes["time"], dtype="float32", crs="EPSG:4326",
                       transform=transform, nodata=np.nan, compress="deflate",
                       tiled=True, BIGTIFF="IF_SAFER") as dst:
        dst.update_tags(variable=str(da.name), units=da.attrs.get("units", ""),
                        calendar=da.time.dt.calendar)
        for i, date in enumerate(da.time.values):
            values = da.isel(time=i).values.astype("float32")
            dst.write(values, i + 1)
            dst.set_band_description(i + 1, date.isoformat())


def save_series(da, args):
    if Path(args.output).suffix.lower() in (".tif", ".tiff"):
        save_geotiff(da, args.output, args.lat, args.lon, args.wrap_longitude)
    elif Path(args.output).suffix.lower() == ".nc":
        save_netcdf(da, args.output)
    else:
        raise ValueError("Output must end in .nc, .tif or .tiff")


def series_arguments(parser):
    parser.add_argument("--input", nargs="+", required=True)
    parser.add_argument("--variable", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--lat", default="lat")
    parser.add_argument("--lon", default="lon")
    parser.add_argument("--wrap-longitude", action="store_true")


def main():
    parser = argparse.ArgumentParser(description="Aggregate monthly data or export annual NetCDF data.")
    series_arguments(parser)
    parser.add_argument("--frequency", choices=["monthly", "annual"], default="monthly")
    parser.add_argument("--method", choices=["mean", "sum", "integrate-second", "integrate-day", "max", "min"])
    parser.add_argument("--output-units")
    parser.add_argument("--drop-incomplete", action="store_true")
    args = parser.parse_args()

    datasets = []
    try:
        data = open_series(args.input, args.variable, datasets)
        if args.frequency == "monthly":
            if args.method is None:
                parser.error("--method is required for monthly input")
            annual = aggregate(data, "monthly", args.method, args.drop_incomplete,
                               args.output_units)
        else:
            if args.method is not None:
                parser.error("Do not specify --method for already annual data")
            validate_frequency(data, "annual")
            annual = data
        save_series(annual, args)

    finally:
        for ds in datasets:
            ds.close()


if __name__ == "__main__":
    main()
