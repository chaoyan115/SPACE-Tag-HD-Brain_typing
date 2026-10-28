#!/usr/bin/env python3
"""Extract reference-free nuclear morphology and H&E intensity features.

The nuclear polygons, not the 20 um expanded cell polygons, define morphology. Features are not
mapped to cell types. The output contains raw measurements and within-section median/MAD z scores.
"""
import argparse
import json
import os
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage
from skimage.color import rgb2hed
from skimage.draw import polygon as draw_polygon
from skimage.measure import regionprops
from shapely.geometry import Polygon

FEATURES = ["area_um2", "perimeter_um", "eccentricity", "solidity",
            "hematoxylin_mean", "hematoxylin_sd"]


def robust_z(values):
    med = np.nanmedian(values, axis=0)
    mad = np.nanmedian(np.abs(values - med[None, :]), axis=0)
    scale = 1.4826 * mad
    scale[scale < 1e-12] = 1.0
    return np.clip((values - med[None, :]) / scale[None, :], -5.0, 5.0), med, mad


def geometry_coordinates(feature):
    geom = feature["geometry"]
    if geom["type"] == "Polygon":
        return geom["coordinates"][0]
    if geom["type"] == "MultiPolygon":
        rings = [poly[0] for poly in geom["coordinates"]]
        return max(rings, key=lambda x: abs(Polygon(x).area))
    raise RuntimeError("unsupported geometry: " + geom["type"])


def main(args):
    cells = pd.read_csv(args.cells, usecols=["cell"])
    wanted = set(cells.cell.astype(str))
    with open(args.scalefactors) as handle:
        sf = json.load(handle)
    hires_scale = float(sf["tissue_hires_scalef"])
    microns_per_pixel = float(sf["microns_per_pixel"])
    rgb = np.asarray(Image.open(args.image).convert("RGB"), dtype=np.uint8)
    hematoxylin = rgb2hed(rgb.astype(np.float32) / 255.0)[:, :, 0].astype(np.float32)
    optical_density = -np.log((rgb.astype(np.float32) + 1.0) / 256.0)
    tissue = optical_density.max(axis=2) > 0.08
    tissue = ndimage.binary_opening(tissue, structure=np.ones((3, 3), bool))
    tissue = ndimage.binary_closing(tissue, structure=np.ones((5, 5), bool))
    np.savez_compressed(args.mask, tissue=tissue, hires_scale=hires_scale,
                        microns_per_pixel=microns_per_pixel, image_shape=np.asarray(rgb.shape[:2]))

    with open(args.geojson) as handle:
        collection = json.load(handle)
    records = []
    limit = args.limit if args.limit > 0 else None
    for feature in collection["features"]:
        numeric = int(feature["properties"]["cell_id"])
        cell = "cellid_{:09d}-1".format(numeric)
        if cell not in wanted:
            continue
        coords = np.asarray(geometry_coordinates(feature), np.float64)
        shape = Polygon(coords)
        if not shape.is_valid:
            shape = shape.buffer(0)
        if shape.is_empty or shape.area <= 0:
            continue
        xmin, ymin = np.floor(coords.min(axis=0)).astype(int)
        xmax, ymax = np.ceil(coords.max(axis=0)).astype(int)
        local_x = coords[:, 0] - xmin
        local_y = coords[:, 1] - ymin
        rr, cc = draw_polygon(local_y, local_x, shape=(max(1, ymax - ymin + 1), max(1, xmax - xmin + 1)))
        binary = np.zeros((max(1, ymax - ymin + 1), max(1, xmax - xmin + 1)), bool)
        binary[rr, cc] = True
        props = regionprops(binary.astype(np.uint8))
        eccentricity = float(props[0].eccentricity) if props else np.nan
        solidity = float(shape.area / max(shape.convex_hull.area, 1e-12))

        hx = coords[:, 0] * hires_scale
        hy = coords[:, 1] * hires_scale
        ix0, iy0 = np.floor([hx.min(), hy.min()]).astype(int)
        ix1, iy1 = np.ceil([hx.max(), hy.max()]).astype(int)
        ix0 = max(ix0, 0); iy0 = max(iy0, 0)
        ix1 = min(ix1, rgb.shape[1] - 1); iy1 = min(iy1, rgb.shape[0] - 1)
        if ix1 < ix0 or iy1 < iy0:
            hmean = hsd = np.nan
        else:
            hr, hc = draw_polygon(hy - iy0, hx - ix0, shape=(iy1 - iy0 + 1, ix1 - ix0 + 1))
            values = hematoxylin[iy0:iy1 + 1, ix0:ix1 + 1][hr, hc]
            hmean = float(values.mean()) if len(values) else np.nan
            hsd = float(values.std()) if len(values) else np.nan
        records.append(dict(cell=cell,
                            area_um2=float(shape.area * microns_per_pixel ** 2),
                            perimeter_um=float(shape.length * microns_per_pixel),
                            eccentricity=eccentricity, solidity=solidity,
                            hematoxylin_mean=hmean, hematoxylin_sd=hsd))
        if limit is not None and len(records) >= limit:
            break

    frame = cells.merge(pd.DataFrame(records), on="cell", how="left", validate="one_to_one")
    if limit is None and frame[FEATURES].isna().any(axis=1).mean() > 0.005:
        raise RuntimeError("more than 0.5% of query cells lack valid nuclear H&E features")
    valid = frame[FEATURES].to_numpy(float)
    z, med, mad = robust_z(valid)
    for j, name in enumerate(FEATURES):
        frame["z_" + name] = z[:, j]
    frame.to_csv(args.output, index=False)
    qc = dict(sample=args.sample, query_cells=len(cells), extracted_cells=len(records),
              missing_fraction=float(frame[FEATURES].isna().any(axis=1).mean()),
              image_width=int(rgb.shape[1]), image_height=int(rgb.shape[0]),
              hires_scale=hires_scale, microns_per_pixel=microns_per_pixel,
              feature_median=dict(zip(FEATURES, med.tolist())),
              feature_mad=dict(zip(FEATURES, mad.tolist())), limit=args.limit)
    with open(args.qc, "w") as handle:
        json.dump(qc, handle, indent=2)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--geojson", required=True)
    parser.add_argument("--image", required=True)
    parser.add_argument("--scalefactors", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--mask", required=True)
    parser.add_argument("--qc", required=True)
    parser.add_argument("--limit", type=int, default=0)
    main(parser.parse_args())
