"""Read blocks of a 3-D scan: a local zarr (v2) level, the same over http(s), or a .npz crop with an offset.

A block that reaches past the edge of the scan comes back padded with zeros.
"""
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numcodecs
import numpy as np


class Volume:
    def __init__(self, path, cache_dir=None):
        self.path = str(path).rstrip("/")
        self.crop = None
        self.missing = 0
        if self.path.endswith(".npz"):
            d = np.load(self.path)
            self.crop, self.offset = d["data"], d["offset"].astype(int)
            self.shape = tuple(int(o + s) for o, s in zip(self.offset, self.crop.shape))
            self.chunks = self.crop.shape
            return
        self.remote = self.path.startswith("http")
        self.cache_dir = cache_dir
        if self.remote:
            import requests
            self.session = requests.Session()
        raw = self._bytes(".zarray")
        if raw is None:
            raise FileNotFoundError(f"no zarr v2 array at {self.path} (give the level too, e.g. .../name.zarr/0)")
        m = json.loads(raw)
        self.shape, self.chunks = tuple(m["shape"]), tuple(m["chunks"])
        self.dtype, self.fill = np.dtype(m["dtype"]), m["fill_value"] or 0
        self.sep = m.get("dimension_separator", ".")
        self.codec = numcodecs.get_codec(m["compressor"]) if m["compressor"] else None
        if m.get("filters"):
            raise ValueError("zarr filters are not supported")

    def _bytes(self, key):
        """Bytes of one stored file, or None if the store does not have it."""
        if not self.remote:
            f = os.path.join(self.path, key)
            if not os.path.exists(f):
                return None
            with open(f, "rb") as h:
                return h.read()
        local = None
        if self.cache_dir:
            local = os.path.join(self.cache_dir, self.path.split("//", 1)[1].replace("/", "_"), key.replace("/", "_"))
            if os.path.exists(local):
                return open(local, "rb").read()
        for attempt in range(6):
            try:
                r = self.session.get(f"{self.path}/{key}", timeout=60)
                if r.status_code < 500:
                    break
            except OSError:                       # the server hung up: wait a little and ask again
                if attempt == 5:
                    raise
            time.sleep(2 ** attempt * 0.5)
        if r.status_code in (403, 404):
            return None
        r.raise_for_status()
        if local:
            os.makedirs(os.path.dirname(local), exist_ok=True)
            with open(local + ".part", "wb") as f:
                f.write(r.content)
            os.replace(local + ".part", local)
        return r.content

    def _chunk(self, idx):
        b = self._bytes(self.sep.join(map(str, idx)))
        if b is None:
            self.missing += 1
            return None
        if self.codec:
            b = self.codec.decode(b)
        return np.frombuffer(b, self.dtype).reshape(self.chunks)

    def read(self, z0, z1, y0, y1, x0, x1, step=1):
        """Block [z0:z1:step, y0:y1, x0:x1]."""
        zs = np.arange(z0, z1, step)
        out = np.zeros((len(zs), y1 - y0, x1 - x0), np.uint8)
        if self.crop is not None:
            oz, oy, ox = self.offset
            sz, sy, sx = self.crop.shape
            a, b = max(y0, oy), min(y1, oy + sy)
            c, d = max(x0, ox), min(x1, ox + sx)
            for i, z in enumerate(zs):
                if oz <= z < oz + sz and a < b and c < d:
                    out[i, a - y0:b - y0, c - x0:d - x0] = self.crop[z - oz, a - oy:b - oy, c - ox:d - ox]
            return out
        lo, hi = (z0, y0, x0), (z1, y1, x1)
        rng = [range(max(l, 0) // c, (min(h, s) - 1) // c + 1) for l, h, s, c in zip(lo, hi, self.shape, self.chunks)]

        def put(idx):
            o = [i * c for i, c in zip(idx, self.chunks)]
            zi = np.flatnonzero((zs >= o[0]) & (zs < o[0] + self.chunks[0]) & (zs < self.shape[0]))
            if not len(zi):
                return
            ch = self._chunk(idx)
            if ch is None:
                return
            a, b = max(y0, o[1], 0), min(y1, o[1] + self.chunks[1], self.shape[1])
            c, d = max(x0, o[2], 0), min(x1, o[2] + self.chunks[2], self.shape[2])
            out[zi, a - y0:b - y0, c - x0:d - x0] = ch[zs[zi] - o[0], a - o[1]:b - o[1], c - o[2]:d - o[2]]

        todo = [(i, j, k) for i in rng[0] for j in rng[1] for k in rng[2]]
        if self.remote:
            with ThreadPoolExecutor(8) as ex:
                list(ex.map(put, todo))
        else:
            for t in todo:
                put(t)
        return out


class Planes:
    """Single planes of a volume, loaded one chunk layer at a time, in windows centred on the scroll's centre line."""

    def __init__(self, vol, centre, radius, zs):
        self.vol, self.centre, self.R, self.zs = vol, centre, int(radius), sorted(int(z) for z in zs)
        self.block = None

    def corner(self, z):
        cx, cy = self.centre(z)
        return int(cx) - self.R, int(cy) - self.R

    def get(self, z):
        """Return (plane, x0, y0); plane has shape (2R, 2R)."""
        x0, y0 = self.corner(z)
        n = 2 * self.R
        if self.block is None or z not in self.block[0]:
            c = self.vol.chunks[0]
            layer = [t for t in self.zs if t // c == z // c] or [z]
            if z not in layer:
                layer = [z]
            corners = np.array([self.corner(t) for t in layer])
            (bx, by), (ex, ey) = corners.min(0), corners.max(0) + n
            data = np.concatenate([self.vol.read(t, t + 1, by, ey, bx, ex) for t in layer]) if len(layer) < 3 else \
                self.vol.read(layer[0], layer[-1] + 1, by, ey, bx, ex, step=int(np.gcd.reduce(np.diff(layer))))
            grid = layer if len(layer) < 3 else list(range(layer[0], layer[-1] + 1, int(np.gcd.reduce(np.diff(layer)))))
            self.block = ({t: i for i, t in enumerate(grid)}, bx, by, data)
        idx, bx, by, data = self.block
        return data[idx[z], y0 - by:y0 - by + n, x0 - bx:x0 - bx + n], x0, y0


def centre_line(path):
    """Centre line ("umbilicus") from the public JSON: a list of control points with x, y, z."""
    pts = json.load(open(path))["control_points"]
    a = np.array(sorted([[p["z"], p["x"], p["y"]] for p in pts]), float)

    def at(z):
        z = np.asarray(z, float)
        return np.interp(z, a[:, 0], a[:, 1]), np.interp(z, a[:, 0], a[:, 2])
    return at
