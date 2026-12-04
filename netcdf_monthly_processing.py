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
    parser = argparse.ArgumentParser(description="Merge and export monthly NetCDF time series.")
    series_arguments(parser)
    parser.add_argument("--start-year", type=int)
    parser.add_argument("--end-year", type=int)
    args = parser.parse_args()

    datasets = []
    try:
        data = open_series(args.input, args.variable, datasets)
        validate_frequency(data, "monthly")
        if args.start_year is not None:
            data = data.where(data.time.dt.year >= args.start_year, drop=True)
        if args.end_year is not None:
            data = data.where(data.time.dt.year <= args.end_year, drop=True)
        if not data.sizes["time"]:
            raise ValueError("No observations in the selected period")
        save_series(data, args)

    finally:
        for ds in datasets:
            ds.close()


if __name__ == "__main__":
    main()
