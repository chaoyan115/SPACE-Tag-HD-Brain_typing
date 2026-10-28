"""Shared constants and display frames for the cell-typing figures.

Display frames (dorsal up, in mm):
  2601   = full-resolution px/py * 0.3444 um/px, rotated 177.3 deg about the section centre, mirrored
           left-right, then rotated -2 deg (fit to the ABBA registration of this section)
  260816 = the 180-deg-rotated centroids (px_rot180/py_rot180 from cells_to_ccf.py) * 0.34427 um/px
"""
import numpy as np

CL = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]
MPP = {"2601": 0.3444, "260816": 0.34427372210080326}


def rot(x, y, cx, cy, deg):
    t = np.radians(deg); dx, dy = x - cx, y - cy
    return cx + np.cos(t) * dx - np.sin(t) * dy, cy + np.sin(t) * dx + np.cos(t) * dy


def frame_2601(px, py):
    x0 = px * MPP["2601"] / 1000; y0 = py * MPP["2601"] / 1000
    cx = (x0.min() + x0.max()) / 2; cy = (y0.min() + y0.max()) / 2
    x, y = rot(x0, y0, cx, cy, 177.3); x = 2 * cx - x; x, y = rot(x, y, cx, cy, -2.0)
    return x, y


def frame_260816(px_rot, py_rot):
    return px_rot * MPP["260816"] / 1000, py_rot * MPP["260816"] / 1000
