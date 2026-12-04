# Climate and Geospatial Processing

Python workflows for processing climate model outputs and satellite observations in global change ecology, terrestrial carbon cycling, and ecosystem research.

## Workflows

| Script | Purpose |
|---|---|
| `netcdf_daily_processing.py` | Daily-to-monthly aggregation |
| `netcdf_monthly_processing.py` | Monthly series merging, selection and export |
| `netcdf_annual_processing.py` | Monthly-to-annual aggregation and annual data export |
| `cmip6_ensemble.py` | Equal-weight multi-model statistics |
| `climate_change_anomalies.py` | Absolute or relative changes against a historical reference period |
| `modis_batch_processing.py` | HDF-EOS tile mosaicking, scaling, optional QA masking and reprojection |

Each script runs independently with the listed dependencies.

## Installation

```bash
pip install -r requirements.txt
```

The MODIS workflow additionally requires GDAL Python bindings with the HDF4/HDF-EOS driver. A conda-forge environment is recommended for a consistent GDAL and Rasterio installation:

```bash
conda create -n climate -c conda-forge python=3.12 numpy xarray netcdf4 cftime dask rasterio gdal
conda activate climate
```

Check that `gdalinfo --formats` lists HDF4 before processing MODIS data. The pip requirements deliberately exclude GDAL because its Python bindings must match the installed native library.

## NetCDF and temporal aggregation

```bash
python netcdf_daily_processing.py --input tas_day.nc --variable tas --method mean --output tas_monthly.nc
python netcdf_monthly_processing.py --input gpp_*.nc --variable gpp --start-year 1982 --end-year 2014 --output gpp_monthly.tif --wrap-longitude
python netcdf_annual_processing.py --input tas_monthly.nc --variable tas --method mean --output tas_annual.nc
python netcdf_annual_processing.py --input pr_monthly.nc --variable pr --method integrate-second --output-units 'kg m-2' --output pr_annual.nc
```

Input files must represent a single variable on an identical grid, with consecutive time periods, consistent units and the same calendar. CF time decoding preserves Gregorian, no-leap and 360-day calendars. The temporal workflows assume daily or monthly values represent full calendar intervals, not irregular sampling or instantaneous observations. Time bounds are not used to infer interval lengths. Duplicate timestamps, gaps and incomplete aggregation periods are rejected; `--drop-incomplete` discards incomplete edge periods. All samples must be valid within a pixel and aggregation period.

Choose `mean` for interval-mean quantities (e.g. temperature), `sum` for already accumulated quantities, and `integrate-second` or `integrate-day` for mean flux rates expressed per second or per day. Annual means of monthly data are weighted by calendar month length. Flux integration changes the time unit only; any mass conversion (e.g. kg C to g C) must be applied separately. Supply the correct integrated unit with `--output-units`. Do not integrate an already accumulated variable. `max` and `min` summarize the input samples, not unobserved subinterval extremes.

Output `.nc` preserves the variable's grid; `.tif` creates a multiband raster with one dated band per period. GeoTIFF export is limited to regular, unrotated WGS84 geographic grids with one-dimensional latitude and longitude coordinates. Coordinate values are interpreted as cell centers. Use `--lat latitude --lon longitude` if needed; `--wrap-longitude` converts longitudes to [-180, 180), and wrapped grids crossing the seam must be regular. Regrid curvilinear, rotated, or nonuniform grids externally before GeoTIFF export. For variables with extra dimensions, select the required level beforehand.

## CMIP6 ensembles and anomalies

```bash
python climate_change_anomalies.py --reference tas_historical_annual.nc --target tas_ssp245_annual.nc --variable tas --baseline 1995 2014 --output ModelA_tas_change.nc
python cmip6_ensemble.py --model ModelA=ModelA_tas_change.nc --model ModelB=ModelB_tas_change.nc --variable tas --frequency annual --output tas_ssp245_ensemble.nc
```

Repeat the anomaly calculation for each model against its own historical reference before combining the anomalies. For monthly data, use `--frequency monthly` in both workflows. Monthly anomalies use a separate climatology for each calendar month; annual anomalies use the mean of annual values. The default baseline is 1995–2014. The baseline must contain all requested months or years, and missing baseline values propagate to the climatology. Use `--relative --minimum-baseline VALUE` only for positive ratio-scale quantities, such as precipitation or GPP, where a percentage change is scientifically meaningful. Temperature differences are normally absolute (K or degrees Celsius).

Supply one prepared file per model and use the same experiment, variable, units, grid and analysis period. Spatial coordinates must match exactly. Monthly and annual data from different calendars are aligned by year/month or year labels, not by original timestamps. The output uses common proleptic Gregorian period labels; these do not represent the original model interval durations. Harmonize units, calendars of accumulated fluxes, and grids before comparing model totals. Regridding, bias correction, member averaging and model-independence weighting are not performed here. Model names are user supplied; do not count different members of one model as different models.

The ensemble returns the mean under the original variable name, sample standard deviation, minimum, maximum and valid-model count. By default, every model must have a valid value; `--minimum-models` can relax this criterion. Inter-model spread is not a confidence interval or the full uncertainty in a projection.

## MODIS processing

```bash
python modis_batch_processing.py --input-dir mod13q1 --output-dir ndvi --subdataset '250m 16 days NDVI' --bounds 70 25 105 40 --resolution 0.01 0.01 --src-nodata -3000 --valid-min -2000 --valid-max 10000 --scale 0.0001
```

The example uses MOD13Q1 Collection 6.1 NDVI scaling. Bounds are in the target CRS (EPSG:4326 by default); resolution is expressed in target CRS units. Use a fixed extent and resolution for all dates. The script groups standard tiled MODIS HDF filenames by product, acquisition date and collection, rejects duplicate tile IDs, masks invalid raw values, applies `physical = raw * scale + offset`, mosaics native tiles and reprojects to the target grid. The default nearest-neighbour method preserves sampled values; use bilinear or average only for appropriate continuous variables. The output covers only available tiles, not necessarily the complete requested region. This workflow is for georeferenced tiled products, not swath data.

An optional QA filter uses `(flags & mask) == value` before resampling. For example, to retain only MOD13Q1 detailed VI quality flags with the two lowest bits equal to zero, add `--qa-subdataset '250m 16 days VI Quality' --qa-mask 0x3 --qa-value 0`. Inspect the actual subdataset name with `gdalinfo` and verify the collection-specific bit definitions and QA fill values first. This is a basic quality screen, not a full cloud, aerosol, snow and land/water screening algorithm. Scaling, valid ranges, and QA rules differ by product; consult the product documentation. No temporal compositing or gap filling is performed.

## References and documentation

- Eyring, V., et al. (2016). Overview of the Coupled Model Intercomparison Project Phase 6 (CMIP6) experimental design and organization. *Geoscientific Model Development*, 9, 1937–1958. https://doi.org/10.5194/gmd-9-1937-2016
- IPCC (2021). *Climate Change 2021: The Physical Science Basis*, Chapter 1. https://www.ipcc.ch/report/ar6/wg1/chapter/chapter-1/
- [CF Metadata Conventions](https://cfconventions.org/)
- [Xarray: weather and climate data](https://docs.xarray.dev/en/stable/user-guide/weather-climate.html)
- [GDAL HDF4 driver](https://gdal.org/en/stable/drivers/raster/hdf4.html) and [GDAL Warp](https://gdal.org/en/stable/programs/gdalwarp.html)
- [NASA MOD13Q1 Collection 6.1 file specification](https://ladsweb.modaps.eosdis.nasa.gov/filespec/MODIS/61/MOD13Q1)

## Sources

Related legacy workflows: `nc2tif_day_bat.py`, `nc2tif_month_bat.py`, `nc2tif_year_bat.py` (wangqiang), `MRTProcessing.py`, and `ParellelMRTProcessing.py`. The scripts here are separate implementations, not exact publication reproductions.

Related research workflows: [vegetation-climate-response](https://github.com/YuxiWang-99/vegetation-climate-response).
