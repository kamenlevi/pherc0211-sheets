"""Read and write tifxyz surfaces (x.tif, y.tif, z.tif, meta.json), the format VC3D loads. Invalid points are -1."""
import json
import os

import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None


def read(folder):
    return np.stack([np.asarray(Image.open(os.path.join(folder, f"{c}.tif")), np.float32) for c in "xyz"], -1)


def read_meta(folder):
    with open(os.path.join(folder, "meta.json")) as f:
        return json.load(f)


def write(folder, points, meta):
    os.makedirs(folder, exist_ok=True)
    for i, c in enumerate("xyz"):
        Image.fromarray(points[:, :, i].astype(np.float32)).save(os.path.join(folder, f"{c}.tif"), compression="tiff_lzw")
    v = points[..., 2] > 0
    meta = dict(meta, format="tifxyz", type="seg", uuid=os.path.basename(folder))
    meta["bbox"] = [points[v].min(0).tolist(), points[v].max(0).tolist()] if v.any() else [[-1] * 3, [-1] * 3]
    with open(os.path.join(folder, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)


def side_by_side(grids, width=4000):
    """Many small grids in one, laid out like lines of text, with two empty points between neighbours."""
    order = sorted(range(len(grids)), key=lambda i: -grids[i].shape[0])
    width = max([width] + [g.shape[1] for g in grids])
    place, x, y, tall = [], 0, 0, 0
    for i in order:
        h, w = grids[i].shape[:2]
        if x + w > width:
            x, y, tall = 0, y + tall + 2, 0
        place.append((i, y, x))
        x, tall = x + w + 2, max(tall, h)
    out = np.full((y + tall, width, 3), -1, np.float32)
    for i, y, x in place:
        h, w = grids[i].shape[:2]
        out[y:y + h, x:x + w] = grids[i]
    return out


def area_cm2(points, voxel_um):
    """Area of the cells whose four corners are valid, two triangles a cell (cells can be slanted)."""
    v = points[..., 2] > 0
    q = v[:-1, :-1] & v[1:, :-1] & v[:-1, 1:] & v[1:, 1:]
    p = points.astype(np.float64)
    a, b, c, d = p[:-1, :-1][q], p[:-1, 1:][q], p[1:, :-1][q], p[1:, 1:][q]
    two = np.linalg.norm(np.cross(b - a, c - a), axis=1) + np.linalg.norm(np.cross(b - d, c - d), axis=1)
    return float(two.sum() / 2 * (voxel_um * 1e-4) ** 2)
