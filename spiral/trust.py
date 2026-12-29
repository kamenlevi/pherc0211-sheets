"""How far can a surface be trusted? Four numbers per area, from the shape, the scan and the surface map alone.

crowding   share of points with a neighbouring turn within 11 voxels (a thin slab round the sheet then cuts the next one)
jumps      share of points with a step of more than 8 voxels to the next point (points are 4 apart)
on_map     share of points with papyrus in the public surface map within 2 voxels
double     share of points whose depth profile shows two separate bright layers within 11 voxels
peak       depth of the brightest layer (voxels, + = away from the centre)

LIMITS are the worst values met in seven areas of PHerc 0211 that lie on hand-made sheets (peak: the worst, 2, plus 1).
An area passes if it is no worse than those on all five.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d, map_coordinates
from scipy.spatial import cKDTree

from . import ridges as rd

LIMITS = dict(crowding=0.26684610208593673, double=0.8075555128328367, jumps=0.03781788351107465,
              on_map=0.9709831588529814, peak=3.0)
DEPTH = np.arange(-24, 24.01, 1.0)


def area_rows(z_first, z_last):
    """Heights at which an area is sampled: every 16th voxel, in one 64-voxel layer out of four."""
    return [z for z in range(int(z_first), int(z_last)) if z % 256 < 64 and z % 16 == 0]


def measure(surfaces, heights, turn, zs, centre, sense, scan, smap):
    """Numbers for both halves of one turn. surfaces/heights: dicts turn -> points / row heights. Returns two dicts."""
    G, row = surfaces[turn], {int(z): i for i, z in enumerate(heights[turn])}
    side = {t: {int(z): i for i, z in enumerate(heights[t])} for t in (turn - 1, turn + 1) if t in surfaces}
    got = [dict(near=[], jump=[], on=[], dbl=[], prof=np.zeros(len(DEPTH)), n=0) for _ in range(2)]
    block = None
    for z in zs:
        if z not in row:
            continue
        i = row[z]
        r = G[i]
        v = r[:, 2] > 0
        if v.sum() < 10:
            continue
        P, c = r[v, :2].astype(np.float64), np.array(centre(z))
        half = ((sense * np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0])) % (2 * np.pi) >= np.pi).astype(int)
        t = gaussian_filter1d(np.gradient(P, axis=0), 2, axis=0)
        t /= np.linalg.norm(t, axis=1, keepdims=True) + 1e-9
        n = np.stack([t[:, 1], -t[:, 0]], 1)
        n *= np.sign(((P - c) * n).sum(1))[:, None]
        z0 = z // 64 * 64
        if block is None or block[0] != z0:
            rows = [row[q] for q in zs if q // 64 * 64 == z0 and q in row]
            A = G[rows]
            A = A[A[..., 2] > 0][:, :2]
            (bx, by), (ex, ey) = np.maximum(np.floor(A.min(0) - 30).astype(int), 0), np.ceil(A.max(0) + 30).astype(int)
            zz = sorted(q for q in zs if q // 64 * 64 == z0)
            st = int(np.gcd.reduce(np.diff(zz))) if len(zz) > 1 else 1
            block = (z0, bx, by, scan.read(zz[0], zz[-1] + 1, by, ey, bx, ex, st),
                     smap.read(zz[0], zz[-1] + 1, by, ey, bx, ex, st), {q: k for k, q in enumerate(range(zz[0], zz[-1] + 1, st))})
        # jumps to the next point in the row and to the row above
        jump = np.r_[np.linalg.norm(np.diff(P, axis=0), axis=1), 0] > 8
        if i + 1 < len(G):
            up = G[i + 1]
            both = v & (up[:, 2] > 0)
            e = np.zeros(len(v))
            e[both] = np.linalg.norm(up[both] - r[both], axis=1)
            jump |= e[v] > 8
        # distance to the turns inside and outside
        d = np.full(len(P), np.inf)
        for tt, rr in side.items():
            q = surfaces[tt][rr[z]] if z in rr else np.zeros((0, 3))
            q = q[q[:, 2] > 0][:, :2] if len(q) else q[:, :2]
            if len(q) > 10:
                d = np.minimum(d, cKDTree(q).query(P)[0])
        # depth profiles
        Q = P[:, None, :] - [block[1], block[2]] + DEPTH[None, :, None] * n[:, None, :]
        at, k = [Q[..., 1].ravel(), Q[..., 0].ravel()], block[5][z]
        I = map_coordinates(block[3][k].astype(np.float32), at, order=1).reshape(len(P), -1)
        F = map_coordinates(rd.smooth(block[4][k]), at, order=1).reshape(len(P), -1)
        dbl = two_layers(I)
        for h in (0, 1):
            m = half == h
            if m.sum() < 3:
                continue
            g = got[h]
            g["near"].append(d[m] <= 11)
            g["jump"].append(jump[m])
            g["on"].append(F[m][:, np.abs(DEPTH) <= 2].max(1) >= rd.LEVEL)
            g["dbl"].append(dbl[m])
            g["prof"] += I[m].sum(0)
            g["n"] += int(m.sum())
    return [summary(g) for g in got]


def two_layers(I):
    S = gaussian_filter1d(I, 1, axis=1)
    W = S[:, np.abs(DEPTH) <= 11]
    span = np.percentile(S, 99, axis=1) - np.percentile(S, 1, axis=1) + 1e-6
    top = np.zeros_like(W, bool)
    top[:, 1:-1] = (W[:, 1:-1] > W[:, :-2]) & (W[:, 1:-1] >= W[:, 2:])
    out = np.zeros(len(I), bool)
    for k in range(len(I)):
        good = [p for p in np.flatnonzero(top[k]) if W[k, p] - W[k, max(0, p - 6):p + 7].min() >= .25 * span[k]]
        out[k] = len(good) >= 2 and max(good) - min(good) >= 4
    return out


def summary(g):
    if not g["n"]:
        return dict(points=0)
    prof, mid = g["prof"] / g["n"], np.abs(DEPTH) <= 8
    r = dict(points=g["n"], crowding=np.concatenate(g["near"]).mean(), jumps=np.concatenate(g["jump"]).mean(),
             on_map=np.concatenate(g["on"]).mean(), double=np.concatenate(g["dbl"]).mean(),
             peak=DEPTH[np.flatnonzero(mid)[np.argmax(prof[mid])]])
    return {k: (int(v) if k == "points" else float(v)) for k, v in r.items()}


def failures(m, limits=LIMITS):
    if not m.get("points"):
        return ["no points"]
    bad = [k for k in ("crowding", "double", "jumps") if m[k] > limits[k]]
    return bad + ["on_map"] * (m["on_map"] < limits["on_map"]) + ["peak"] * (abs(m["peak"]) > limits["peak"])
