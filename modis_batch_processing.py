import argparse
from collections import defaultdict
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np
from osgeo import gdal, osr

NODATA = -9999.0
PATTERN = re.compile(r"^([A-Za-z0-9]+)\.(A\d{7})\.(h\d{2}v\d{2})\.(\d{3})\.")


def group_tiles(root):
    groups = defaultdict(dict)
    for path in sorted(Path(root).rglob("*")):
        if not path.is_file() or path.suffix.lower() != ".hdf":
            continue
        match = PATTERN.match(path.name)
        if not match:
            continue
        product, date, tile, collection = match.groups()
        key = product, date, collection
        if tile in groups[key]:
            raise ValueError(f"Duplicate tile for {key}: {tile}")
        groups[key][tile] = path
    if not groups:
        raise ValueError("No tiled MODIS HDF files found")
    return groups


def open_layer(path, name):
    root = gdal.Open(str(path))
    matches = [uri for uri, _ in root.GetSubDatasets()
               if uri.rsplit(":", 1)[-1] == name]
    if len(matches) != 1:
        raise ValueError(f"Expected one subdataset named {name}: {path.name}")
    ds = gdal.Open(matches[0])
    if ds.RasterCount != 1 or not ds.GetProjection():
        raise ValueError(f"Expected a georeferenced single-band grid: {path.name}")
    return ds


def same_crs(a, b):
    s1, s2 = osr.SpatialReference(), osr.SpatialReference()
    s1.ImportFromWkt(a)
    s2.ImportFromWkt(b)
    return bool(s1.IsSame(s2))


def prepare_tile(path, output, args):
    src = open_layer(path, args.subdataset)
    band = src.GetRasterBand(1)
    fill = args.src_nodata if args.src_nodata is not None else band.GetNoDataValue()
    if fill is None:
        raise ValueError(f"Missing fill value; specify --src-nodata: {path.name}")
    qa = open_layer(path, args.qa_subdataset) if args.qa_subdataset else None
    if qa is not None:
        if (qa.RasterXSize, qa.RasterYSize) != (src.RasterXSize, src.RasterYSize) or \
                not np.allclose(qa.GetGeoTransform(), src.GetGeoTransform(), rtol=0, atol=1e-7) or \
                not same_crs(qa.GetProjection(), src.GetProjection()):
            raise ValueError(f"QA and science grids differ: {path.name}")
        qa_band = qa.GetRasterBand(1)
        qa_fill = args.qa_nodata if args.qa_nodata is not None else qa_band.GetNoDataValue()
    dst = gdal.GetDriverByName("GTiff").Create(
        str(output), src.RasterXSize, src.RasterYSize, 1, gdal.GDT_Float32,
        options=["TILED=YES", "COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER"])
    dst.SetGeoTransform(src.GetGeoTransform())
    dst.SetProjection(src.GetProjection())
    out = dst.GetRasterBand(1)
    out.SetNoDataValue(NODATA)
    for y in range(0, src.RasterYSize, 256):
        h = min(256, src.RasterYSize - y)
        raw = band.ReadAsArray(0, y, src.RasterXSize, h)
        valid = np.isfinite(raw) & (raw != fill)
        if args.valid_min is not None:
            valid &= raw >= args.valid_min
        if args.valid_max is not None:
            valid &= raw <= args.valid_max
        if qa is not None:
            flags = qa_band.ReadAsArray(0, y, src.RasterXSize, h)
            if not np.issubdtype(flags.dtype, np.integer):
                raise ValueError("QA flags must be integers")
            valid &= (flags.astype(np.uint64) & args.qa_mask) == args.qa_value
            if qa_fill is not None:
                valid &= flags != qa_fill
        values = raw.astype(np.float64) * args.scale + args.offset
        if np.any(valid & (values.astype(np.float32) == NODATA)):
            raise ValueError("Scaled valid values conflict with output NoData")
        out.WriteArray(np.where(valid, values, NODATA).astype(np.float32), 0, y)
    out.FlushCache()
    out = dst = qa = src = None


def process_group(key, tiles, args):
    product, date, collection = key
    safe_name = re.sub(r"[^A-Za-z0-9_-]+", "_", args.subdataset).strip("_")
    output = Path(args.output_dir) / f"{product}.{date}.{collection}.{safe_name}.tif"
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(prefix="modis_") as directory:
        prepared = []
        reference = None
        for tile, path in sorted(tiles.items()):
            tmp = Path(directory) / f"{tile}.tif"
            prepare_tile(path, tmp, args)
            ds = gdal.Open(str(tmp))
            gt = ds.GetGeoTransform()
            if gt[1] <= 0 or gt[5] >= 0 or gt[2] != 0 or gt[4] != 0:
                raise ValueError("Expected north-up MODIS tile grids")
            if reference is None:
                reference = gt, ds.GetProjection()
            else:
                base, crs = reference
                offsets = [(gt[0] - base[0]) / base[1], (gt[3] - base[3]) / base[5]]
                if not same_crs(crs, ds.GetProjection()) or \
                        not np.allclose([gt[1], gt[5]], [base[1], base[5]], rtol=1e-7, atol=0) or \
                        not np.allclose(offsets, np.round(offsets), rtol=0, atol=1e-4):
                    raise ValueError("MODIS tile grids are not aligned")
            ds = None
            prepared.append(str(tmp))
        vrt = gdal.BuildVRT(str(Path(directory) / "mosaic.vrt"), prepared,
                            srcNodata=NODATA, VRTNodata=NODATA)
        if vrt is None:
            raise RuntimeError("Could not build MODIS mosaic")
        result = gdal.Warp(str(output), vrt, format="GTiff", dstSRS=args.crs,
                           outputBounds=args.bounds, xRes=args.resolution[0],
                           yRes=args.resolution[1], resampleAlg=args.resampling,
                           srcNodata=NODATA, dstNodata=NODATA, outputType=gdal.GDT_Float32,
                           multithread=True, creationOptions=["TILED=YES", "COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER"])
        if result is None:
            raise RuntimeError(f"Warp failed: {output}")
        result.SetMetadataItem("MODIS_PRODUCT", product)
        result.SetMetadataItem("MODIS_DATE", date)
        result.SetMetadataItem("MODIS_COLLECTION", collection)
        result.SetMetadataItem("SUBDATASET", args.subdataset)
        result.SetMetadataItem("TILE_COUNT", str(len(tiles)))
        result.SetMetadataItem("APPLIED_SCALE", str(args.scale))
        result.SetMetadataItem("APPLIED_OFFSET", str(args.offset))
        result.FlushCache()
        result = vrt = None
    print(output)


def main():
    parser = argparse.ArgumentParser(description="Mosaic and reproject tiled MODIS HDF-EOS products.")
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--subdataset", required=True, help="Exact HDF-EOS data field name")
    parser.add_argument("--crs", default="EPSG:4326")
    parser.add_argument("--bounds", nargs=4, type=float, required=True, metavar=("XMIN", "YMIN", "XMAX", "YMAX"))
    parser.add_argument("--resolution", nargs=2, type=float, required=True, metavar=("DX", "DY"))
    parser.add_argument("--resampling", choices=["near", "bilinear", "average", "cubic", "mode"], default="near")
    parser.add_argument("--src-nodata", type=float)
    parser.add_argument("--valid-min", type=float)
    parser.add_argument("--valid-max", type=float)
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--offset", type=float, default=0.0)
    parser.add_argument("--qa-subdataset")
    parser.add_argument("--qa-mask", type=lambda x: int(x, 0))
    parser.add_argument("--qa-value", type=lambda x: int(x, 0))
    parser.add_argument("--qa-nodata", type=int)
    args = parser.parse_args()
    if args.qa_subdataset:
        if args.qa_mask is None or args.qa_value is None or args.qa_mask <= 0 or args.qa_value < 0 or args.qa_value & ~args.qa_mask:
            parser.error("QA requires a positive mask and a value contained in that mask")
    elif args.qa_mask is not None or args.qa_value is not None or args.qa_nodata is not None:
        parser.error("QA options require --qa-subdataset")
    if args.valid_min is not None and args.valid_max is not None and args.valid_min > args.valid_max:
        parser.error("Invalid raw value range")
    x0, y0, x1, y1 = args.bounds
    dx, dy = args.resolution
    if not np.isfinite([x0, y0, x1, y1, dx, dy, args.scale, args.offset]).all() or dx <= 0 or dy <= 0 or x1 <= x0 or y1 <= y0 or args.scale == 0:
        parser.error("Invalid output grid or scaling")
    size = np.array([(x1 - x0) / dx, (y1 - y0) / dy])
    if np.any(size < 1) or not np.allclose(size, np.round(size), rtol=0, atol=1e-6):
        parser.error("Bounds must be divisible by the requested resolution")
    gdal.UseExceptions()
    Path(args.output_dir).mkdir(parents=True, exist_ok=True)
    for key, tiles in sorted(group_tiles(args.input_dir).items()):
        process_group(key, tiles, args)


if __name__ == "__main__":
    main()
