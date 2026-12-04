#!/usr/bin/env python3
"""
Terrain Basemap Generator
=========================
Builds cartographic terrain-relief basemap layers (hypsometric tint, hillshade,
and a combined "terrain" preset) from a bare-earth DEM, reprojected to match the
study-area raster grid.

NOTE on the DEM source: this thesis's target bare-earth DEM is FABDEM, but no
FABDEM tile covering Huai Kha Khaeng has been supplied yet (it is distributed
through a registration-gated portal, not fetchable automatically). Per explicit
instruction, this script defaults to the "dem" band already baked into the
Sentinel-2 predictor composites (`shared/raster/2019_dec_Composite.tif`, GLO-30
elevation extracted in Google Earth Engine) as a stand-in. GLO-30 is a
DSM (includes canopy/building height), not a true bare-earth DEM, so relief here
will be somewhat canopy-influenced. Swap in real FABDEM later via --dem/--band
without changing anything else.

Pipeline per output:
  1. Read the DEM band and reproject it onto the --dst-crs grid at --resolution
     metres/pixel (bilinear resampling; nearest-valid fill for the thin halo of
     pixels the reprojection leaves unmapped, purely to keep the shading kernel
     well-defined at the edge — those pixels are still masked out via alpha).
  2. Hillshade: Horn's method 3x3 gradient -> slope/aspect -> Lambertian
     reflectance from a light source at --azimuth/--altitude degrees, giving a
     0-1 brightness raster.
  3. Hypsometric tint: elevation linearly interpolated through a muted ramp
     (green lowland -> tan foothill -> grayish-brown ridge), Google-Terrain-like
     but pale enough to read under a thematic overlay.
  4. Presets:
       - "hypso"     : tint only, RGBA GeoTIFF (alpha marks the valid extent).
       - "hillshade" : relief only, grayscale+alpha GeoTIFF meant to sit as a
                       transparent overlay (or a Multiply-blend layer) on top of
                       other layers.
       - "terrain"   : hypso RGB multiplied by hillshade brightness, RGBA.
  All GeoTIFFs are DEFLATE-compressed, tiled, and get internal overviews built.
  Each is also exported as a PNG for quick viewing/slides.

Usage:
    python shared/scripts/terrain_basemap.py
    python shared/scripts/terrain_basemap.py --preset hillshade --azimuth 335 --altitude 35
"""

import argparse
import os

import numpy as np
import rasterio
from rasterio.enums import ColorInterp, Resampling
from rasterio.warp import calculate_default_transform, reproject
from scipy.ndimage import distance_transform_edt
from PIL import Image

DEFAULT_DEM_PATH = "shared/raster/2019_dec_Composite.tif"
DEFAULT_DEM_BAND = "dem"
DEFAULT_DST_CRS = "EPSG:32647"
DEFAULT_RESOLUTION = 30.0
DEFAULT_AZIMUTH = 315.0
DEFAULT_ALTITUDE = 45.0
OUTPUT_DIR = "result/terrain_basemap"

# Elevation fraction -> muted RGB, pale Google-Terrain-like ramp: sage green
# lowland, through tan/light-brown foothills, to grayish-brown ridgelines.
RAMP = [
    (0.00, (170, 190, 160)),
    (0.20, (196, 199, 158)),
    (0.40, (214, 197, 152)),
    (0.60, (219, 189, 158)),
    (0.80, (206, 176, 160)),
    (1.00, (190, 178, 178)),
]


def load_and_reproject_dem(dem_path, band_name, dst_crs, resolution):
    """Read one band from a multi-band raster by its description and reproject it.

    Returns (dem, valid_mask, transform, crs) where `dem` has nearest-valid
    values filled into the thin unmapped-pixel halo and `valid_mask` marks the
    true reprojected footprint.
    """
    with rasterio.open(dem_path) as src:
        descriptions = list(src.descriptions) if src.descriptions else []
        if band_name not in descriptions:
            raise ValueError(
                f"Band '{band_name}' not found in {dem_path}. "
                f"Available bands: {descriptions}"
            )
        band_idx = descriptions.index(band_name) + 1

        dst_transform, dst_width, dst_height = calculate_default_transform(
            src.crs, dst_crs, src.width, src.height, *src.bounds,
            resolution=resolution,
        )

        dem = np.full((dst_height, dst_width), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(src, band_idx),
            destination=dem,
            src_transform=src.transform,
            src_crs=src.crs,
            dst_transform=dst_transform,
            dst_crs=dst_crs,
            dst_nodata=np.nan,
            resampling=Resampling.bilinear,
        )

    valid_mask = ~np.isnan(dem)
    if not valid_mask.all():
        fill_idx = distance_transform_edt(
            ~valid_mask, return_distances=False, return_indices=True
        )
        dem = dem[tuple(fill_idx)]

    return dem, valid_mask, dst_transform, dst_crs


def horn_gradient(z, cellsize):
    """dz/dx, dz/dy via Horn's (1981) weighted 3x3 finite-difference kernel."""
    zp = np.pad(z, 1, mode="edge")
    z1, z2, z3 = zp[:-2, :-2], zp[:-2, 1:-1], zp[:-2, 2:]
    z4, z6 = zp[1:-1, :-2], zp[1:-1, 2:]
    z7, z8, z9 = zp[2:, :-2], zp[2:, 1:-1], zp[2:, 2:]
    dzdx = ((z3 + 2 * z6 + z9) - (z1 + 2 * z4 + z7)) / (8 * cellsize)
    dzdy = ((z7 + 2 * z8 + z9) - (z1 + 2 * z2 + z3)) / (8 * cellsize)
    return dzdx, dzdy


def compute_hillshade(dem, cellsize, azimuth, altitude):
    """Lambertian hillshade, brightness in [0, 1]. Azimuth/altitude in degrees."""
    dzdx, dzdy = horn_gradient(dem, cellsize)
    slope = np.arctan(np.hypot(dzdx, dzdy))
    aspect = np.arctan2(dzdy, -dzdx)

    zenith = np.radians(90.0 - altitude)
    azimuth_math = np.radians((360.0 - azimuth + 90.0) % 360.0)

    shaded = np.cos(zenith) * np.cos(slope) + np.sin(zenith) * np.sin(slope) * np.cos(
        azimuth_math - aspect
    )
    return np.clip(shaded, 0.0, 1.0)


def compute_hypsometric_tint(dem, ramp=RAMP):
    """Elevation -> RGB in [0, 255] (float) via piecewise-linear interpolation."""
    elev_min, elev_max = float(np.min(dem)), float(np.max(dem))
    span = max(elev_max - elev_min, 1e-6)
    norm = np.clip((dem - elev_min) / span, 0.0, 1.0)

    stops = np.array([s for s, _ in ramp])
    colors = np.array([c for _, c in ramp], dtype=np.float64)
    rgb = np.stack(
        [np.interp(norm, stops, colors[:, ch]) for ch in range(3)], axis=-1
    )
    return rgb, elev_min, elev_max


def write_geotiff(path, bands, transform, crs, colorinterp, overview_levels=(2, 4, 8, 16)):
    """Write a uint8 multi-band GeoTIFF, DEFLATE-compressed with overviews."""
    height, width = bands[0].shape
    profile = {
        "driver": "GTiff",
        "height": height,
        "width": width,
        "count": len(bands),
        "dtype": "uint8",
        "crs": crs,
        "transform": transform,
        "compress": "deflate",
        "predictor": 2,
        "zlevel": 9,
        "tiled": True,
        "blockxsize": 256,
        "blockysize": 256,
    }
    levels = [lv for lv in overview_levels if min(height, width) // lv >= 32]

    os.makedirs(os.path.dirname(path), exist_ok=True)
    with rasterio.open(path, "w", **profile) as dst:
        for i, band in enumerate(bands, start=1):
            dst.write(band, i)
        dst.colorinterp = colorinterp
        if levels:
            dst.build_overviews(levels, Resampling.average)
            dst.update_tags(ns="rio_overview", resampling="average")
    print(f"  wrote {path} ({width}x{height}, {len(bands)} bands, overviews {levels})")


def export_png(path, bands):
    """Export the same uint8 bands as a PNG (RGBA for 4 bands, LA for 2)."""
    arr = np.stack(bands, axis=-1)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    Image.fromarray(arr).save(path)
    print(f"  wrote {path}")


def to_alpha(valid_mask):
    return np.where(valid_mask, 255, 0).astype(np.uint8)


def main():
    parser = argparse.ArgumentParser(description="Generate terrain basemap layers from a DEM band.")
    parser.add_argument("--dem", default=DEFAULT_DEM_PATH, help="Path to the source raster.")
    parser.add_argument("--band", default=DEFAULT_DEM_BAND, help="Band description to read as elevation.")
    parser.add_argument("--dst-crs", default=DEFAULT_DST_CRS, help="Target CRS for the output grid.")
    parser.add_argument("--resolution", type=float, default=DEFAULT_RESOLUTION, help="Output pixel size (metres).")
    parser.add_argument("--azimuth", type=float, default=DEFAULT_AZIMUTH, help="Sun azimuth, degrees clockwise from north.")
    parser.add_argument("--altitude", type=float, default=DEFAULT_ALTITUDE, help="Sun altitude above horizon, degrees.")
    parser.add_argument(
        "--preset", choices=["terrain", "hypso", "hillshade", "all"], default="all",
        help="Which output(s) to generate.",
    )
    parser.add_argument("--out-dir", default=OUTPUT_DIR, help="Output root directory.")
    args = parser.parse_args()

    print(f"Reading '{args.band}' band from {args.dem} and reprojecting to {args.dst_crs} @ {args.resolution} m ...")
    dem, valid_mask, transform, crs = load_and_reproject_dem(
        args.dem, args.band, args.dst_crs, args.resolution
    )
    alpha = to_alpha(valid_mask)

    map_dir = os.path.join(args.out_dir, "map")
    plot_dir = os.path.join(args.out_dir, "plot")

    want = {args.preset} if args.preset != "all" else {"terrain", "hypso", "hillshade"}

    hypso_rgb = None
    hillshade_gray = None

    if {"hypso", "terrain"} & want:
        hypso_rgb, elev_min, elev_max = compute_hypsometric_tint(dem)
        print(f"  hypsometric tint: elevation range {elev_min:.1f}-{elev_max:.1f} m")

    if {"hillshade", "terrain"} & want:
        hillshade_gray = compute_hillshade(dem, args.resolution, args.azimuth, args.altitude)
        print(f"  hillshade: azimuth={args.azimuth} altitude={args.altitude}")

    if "hypso" in want:
        bands = [np.clip(hypso_rgb[..., ch], 0, 255).astype(np.uint8) for ch in range(3)] + [alpha]
        write_geotiff(
            os.path.join(map_dir, "hypso.tif"), bands, transform, crs,
            [ColorInterp.red, ColorInterp.green, ColorInterp.blue, ColorInterp.alpha],
        )
        export_png(os.path.join(plot_dir, "hypso.png"), bands)

    if "hillshade" in want:
        hs_u8 = np.clip(np.round(hillshade_gray * 255), 0, 255).astype(np.uint8)
        bands = [hs_u8, alpha]
        write_geotiff(
            os.path.join(map_dir, "hillshade.tif"), bands, transform, crs,
            [ColorInterp.gray, ColorInterp.alpha],
        )
        export_png(os.path.join(plot_dir, "hillshade.png"), bands)

    if "terrain" in want:
        blended = hypso_rgb * hillshade_gray[..., None]
        bands = [np.clip(blended[..., ch], 0, 255).astype(np.uint8) for ch in range(3)] + [alpha]
        write_geotiff(
            os.path.join(map_dir, "terrain.tif"), bands, transform, crs,
            [ColorInterp.red, ColorInterp.green, ColorInterp.blue, ColorInterp.alpha],
        )
        export_png(os.path.join(plot_dir, "terrain.png"), bands)

    print("Done.")


if __name__ == "__main__":
    main()
