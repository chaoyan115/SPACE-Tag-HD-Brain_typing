#!/usr/bin/env python3
"""H&E tissue mask used to cut spatial links that cross tissue gaps.

A hires-image pixel is tissue when its maximum optical density over RGB exceeds 0.08, followed by a
3 x 3 binary opening and a 5 x 5 closing.
usage: tissue_mask.py TISSUE_HIRES_IMAGE.png SCALEFACTORS.json OUT.npz
"""
import json
import sys
import numpy as np
from PIL import Image
from scipy import ndimage


def main(image, scalefactors, out):
    with open(scalefactors) as handle:
        sf = json.load(handle)
    hires_scale = float(sf["tissue_hires_scalef"])
    microns_per_pixel = float(sf["microns_per_pixel"])
    rgb = np.asarray(Image.open(image).convert("RGB"), dtype=np.uint8)
    optical_density = -np.log((rgb.astype(np.float32) + 1.0) / 256.0)
    tissue = optical_density.max(axis=2) > 0.08
    tissue = ndimage.binary_opening(tissue, structure=np.ones((3, 3), bool))
    tissue = ndimage.binary_closing(tissue, structure=np.ones((5, 5), bool))
    np.savez_compressed(out, tissue=tissue, hires_scale=hires_scale,
                        microns_per_pixel=microns_per_pixel, image_shape=np.asarray(rgb.shape[:2]))
    print("{}: tissue fraction {:.3f} of {} x {} px".format(out, tissue.mean(), *rgb.shape[:2]), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
