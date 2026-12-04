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


## NetCDF and temporal aggregation

```bash
python netcdf_daily_processing.py --input tas_day.nc --variable tas --method mean --output tas_monthly.nc
python netcdf_monthly_processing.py --input gpp_*.nc --variable gpp --start-year 1982 --end-year 2014 --output gpp_monthly.tif --wrap-longitude
python netcdf_annual_processing.py --input tas_monthly.nc --variable tas --method mean --output tas_annual.nc
python netcdf_annual_processing.py --input pr_monthly.nc --variable pr --method integrate-second --output-units 'kg m-2' --output pr_annual.nc
```

Input files must represent a single variable on an identical grid, with consecutive time periods, consistent units and the same calendar. CF time decoding preserves Gregorian, no-leap and 360-day calendars.

Choose `mean` for interval-mean quantities (e.g. temperature), `sum` for already accumulated quantities, and `integrate-second` or `integrate-day` for mean flux rates expressed per second or per day. Annual means of monthly data are weighted by calendar month length. 

Output `.nc` preserves the variable's grid; `.tif` creates a multiband raster with one dated band per period. 

## CMIP6 ensembles and anomalies

```bash
python climate_change_anomalies.py --reference tas_historical_annual.nc --target tas_ssp245_annual.nc --variable tas --baseline 1995 2014 --output ModelA_tas_change.nc
python cmip6_ensemble.py --model ModelA=ModelA_tas_change.nc --model ModelB=ModelB_tas_change.nc --variable tas --frequency annual --output tas_ssp245_ensemble.nc
```

Repeat the anomaly calculation for each model against its own historical reference before combining the anomalies. For monthly data, use `--frequency monthly` in both workflows. Monthly anomalies use a separate climatology for each calendar month; annual anomalies use the mean of annual values. The default baseline is 1995–2014.


## MODIS processing

```bash
python modis_batch_processing.py --input-dir mod13q1 --output-dir ndvi --subdataset '250m 16 days NDVI' --bounds 70 25 105 40 --resolution 0.01 0.01 --src-nodata -3000 --valid-min -2000 --valid-max 10000 --scale 0.0001
```

The example uses MOD13Q1 Collection 6.1 NDVI scaling. Bounds are in the target CRS (EPSG:4326 by default); resolution is expressed in target CRS units. Use a fixed extent and resolution for all dates. The script groups standard tiled MODIS HDF filenames by product, acquisition date and collection, rejects duplicate tile IDs, masks invalid raw values, applies `physical = raw * scale + offset`, mosaics native tiles and reprojects to the target grid. 


## References and documentation

- IPCC (2021). *Climate Change 2021: The Physical Science Basis*, Chapter 1. https://www.ipcc.ch/report/ar6/wg1/chapter/chapter-1/
- [CF Metadata Conventions](https://cfconventions.org/)
- [Xarray: weather and climate data](https://docs.xarray.dev/en/stable/user-guide/weather-climate.html)
- [GDAL HDF4 driver](https://gdal.org/en/stable/drivers/raster/hdf4.html) and [GDAL Warp](https://gdal.org/en/stable/programs/gdalwarp.html)
- [NASA MOD13Q1 Collection 6.1 file specification](https://ladsweb.modaps.eosdis.nasa.gov/filespec/MODIS/61/MOD13Q1)
