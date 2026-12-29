"""Turn the numbered lines into one surface per turn: grid, repair, fine placement on the scan."""
import glob
import os

import numpy as np
from scipy.ndimage import gaussian_filter1d, label, map_coordinates, median_filter

from . import ridges as rd
from .core import TAU

CELL = 4.0          # voxels between two columns
GAP = 40.0          # a longer jump along the sheet is left open
SNAP = 3.0          # voxels: how far the fine placement may move a point


def curve(d, turn):
    """The line of one turn in one plane, sorted by angle, stray pixels removed."""
    m = (d["phi"] >= TAU * turn) & (d["phi"] < TAU * (turn + 1)) & (d["agree"] >= 0.6)
    if "stable" in d:
        m &= d["stable"]
    if m.sum() < 50:
        return None
    x, y, ph = d["x"][m].astype(float), d["y"][m].astype(float), d["phi"][m]
    o = np.argsort(ph)
    x, y, ph = x[o], y[o], ph[o]
    r = np.hypot(x - d["c"][0], y - d["c"][1])
    w = np.radians(0.5)
    mid = np.array([np.median(r[a:b]) for a, b in zip(np.searchsorted(ph, ph - w), np.searchsorted(ph, ph + w))])
    k = np.abs(r - mid) <= 20.0
    x, y, ph = x[k], y[k], ph[k]
    if len(x) < 50:
        return None
    x, y = median_filter(x, 5, mode="nearest"), median_filter(y, 5, mode="nearest")
    st = np.hypot(np.diff(x), np.diff(y))
    return x, y, ph, np.r_[0.0, np.cumsum(np.where(st > GAP, 0.0, st))], np.r_[False, st > GAP]


def grid(folder, turn, zs):
    """Rows = planes, columns = length along the sheet, lined up between planes by the angle. Returns points, heights."""
    rows = []
    for z in zs:
        f = os.path.join(folder, f"z{z:05d}.npz")
        r = curve(dict(np.load(f)), turn) if os.path.exists(f) else None
        if r is not None:
            rows.append((z,) + r)
    if len(rows) < 2:
        return None, None
    knots = TAU * turn + np.radians(np.arange(0, 360 + 1e-6, 10.0))
    UK = np.array([np.interp(knots, ph, u, left=np.nan, right=np.nan) for _, _, _, ph, u, _ in rows])
    with np.errstate(all="ignore"):
        inc = np.nanmedian(np.diff(UK, axis=1), axis=0)
    inc = np.where(np.isfinite(inc), inc, np.nanmedian(inc))
    ref = np.r_[0.0, np.cumsum(inc)]
    if not np.isfinite(ref[-1]):
        return None, None
    n = int(ref[-1] / CELL) + 1
    G, col = np.full((len(rows), n, 3), -1.0, np.float32), np.arange(n) * CELL
    for i, (z, x, y, ph, u, brk) in enumerate(rows):
        uk = UK[i]
        ok = np.isfinite(uk)
        if ok.sum() < 2:
            continue
        a, b = uk[ok][0], uk[ok][-1]
        uw = np.interp(u, uk[ok], ref[ok])
        uw = np.where(u < a, ref[ok][0] - (a - u), uw)
        uw = np.where(u > b, ref[ok][-1] + (u - b), uw)
        sel = (col >= uw[0]) & (col <= uw[-1])
        gx, gy, bad = np.interp(col[sel], uw, x), np.interp(col[sel], uw, y), np.zeros(sel.sum(), bool)
        for k in np.flatnonzero(brk):
            bad |= (col[sel] > uw[k - 1] - CELL) & (col[sel] < uw[k] + CELL)
        G[i, sel] = np.where(bad[:, None], -1, np.stack([gx, gy, np.full(len(gx), z)], 1))
    G[(G < 0).any(2)] = -1
    # a point more than 8 voxels from the middle of its neighbours above and below is left open
    v, out = G[..., 2] > 0, G.copy()
    for i in range(len(G)):
        nb = [k for k in range(max(0, i - 2), min(len(G), i + 3)) if k != i]
        S = np.where(v[nb][..., None], G[nb][..., :2], np.nan)
        with np.errstate(all="ignore"):
            med = np.nanmedian(S, axis=0)
        out[i, v[i] & (v[nb].sum(0) >= 2) & (np.hypot(*(G[i, :, :2] - med).T) > 8.0)] = -1
    return out, np.array([r[0] for r in rows], float)


def repair(G, row_step):
    """Mend single spikes, cut where the surface jumps to another sheet, drop crumbs."""
    G = G.copy()
    v = G[..., 2] > 0
    H, W = v.shape

    def med5(a):
        p = np.pad(np.where(v, a, np.nan), 2, constant_values=np.nan)
        st = np.stack([p[i:i + H, j:j + W] for i in range(5) for j in range(5)], 0)
        with np.errstate(all="ignore"):
            return np.nanmedian(st, 0), np.isfinite(st).sum(0)
    for _ in range(2):
        (mx, n), (my, _) = med5(G[..., 0]), med5(G[..., 1])
        s = v & (n >= 13) & (np.hypot(G[..., 0] - mx, G[..., 1] - my) > 6.0)
        G[..., 0][s], G[..., 1][s] = mx[s], my[s]
    bad = np.zeros(v.shape, bool)
    e = np.hypot(*(G[:, 1:, :2] - G[:, :-1, :2]).transpose(2, 0, 1))
    b = v[:, 1:] & v[:, :-1] & (e > 8.0)
    bad[:, 1:] |= b
    bad[:, :-1] |= b
    e = np.hypot(*(G[1:, :, :2] - G[:-1, :, :2]).transpose(2, 0, 1))
    b = v[1:] & v[:-1] & (e > 13.9 * row_step / 8.0)
    bad[1:] |= b
    bad[:-1] |= b
    v2 = v & ~bad
    L, _ = label(v2)
    small = np.bincount(L.ravel()) < 200
    small[0] = False
    G[~(v2 & ~small[L])] = -1
    return G


def densify(G, zr, dz=4):
    znew = np.arange(zr[0], zr[-1] + 1e-6, dz)
    out = np.full((len(znew), G.shape[1], 3), -1.0, np.float32)
    for i, z in enumerate(znew):
        k = min(max(np.searchsorted(zr, z), 1), len(zr) - 1)
        t = (z - zr[k - 1]) / (zr[k] - zr[k - 1])
        if abs(z - zr[k - 1]) < 1e-6:
            out[i] = G[k - 1]
            continue
        A, B = G[k - 1], G[k]
        ok = (A[:, 2] > 0) & (B[:, 2] > 0)
        out[i, ok, :2] = A[ok, :2] * (1 - t) + B[ok, :2] * t
        out[i, ok, 2] = z
    return out, znew


def outward(P, sense):
    t = gaussian_filter1d(np.gradient(P, axis=0), 2, axis=0)
    t /= np.linalg.norm(t, axis=1, keepdims=True) + 1e-9
    return sense * np.stack([t[:, 1], -t[:, 0]], 1)


def profile_box(P, block):
    """Clip a small box round the points out of a loaded block (z0, x0, y0, scan, surface map)."""
    lo, hi = np.floor(P.min(0) - 12).astype(int), np.ceil(P.max(0) + 12).astype(int)
    return lo, slice(lo[1] - block[2], hi[1] - block[2]), slice(lo[0] - block[1], hi[0] - block[1])


def place(G, zs, sense, scan, smap, layer=64):
    """Move every point (at most 3 voxels) to the inner face of its sheet: the steepest rise from dark to bright.

    A move never goes past the middle to the next sheet; the moves are smoothed over 5 x 5 cells.
    """
    s = np.arange(-8, 8.01, 0.5)
    win, vv, move = np.abs(s) <= SNAP, G[..., 2] > 0, np.zeros(G.shape[:2], np.float32)
    block = None
    for i, z in enumerate(zs.astype(int)):
        v = vv[i]
        if v.sum() < 5:
            continue
        P = G[i, v, :2].astype(np.float64)
        n = outward(P, sense)
        z0 = z // layer * layer
        if block is None or block[0] != z0:
            r = (zs >= z0) & (zs < z0 + layer)
            Pb = G[r][vv[r]][:, :2]
            (bx, by), (ex, ey) = np.floor(Pb.min(0) - 12).astype(int), np.ceil(Pb.max(0) + 12).astype(int)
            block = (z0, bx, by, scan.read(z0, z0 + layer, by, ey, bx, ex), smap.read(z0, z0 + layer, by, ey, bx, ex))
        lo, sy, sx = profile_box(P, block)
        ct, mm = block[3][z - z0, sy, sx].astype(np.float32), rd.smooth(block[4][z - z0, sy, sx])
        Q = P[:, None, :] - lo + s[None, :, None] * n[:, None, :]
        at = [Q[..., 1].ravel(), Q[..., 0].ravel()]
        I = map_coordinates(ct, at, order=1).reshape(len(P), len(s))
        rise = np.gradient(gaussian_filter1d(I, 2, axis=1), axis=1)
        F = map_coordinates(mm, at, order=1).reshape(len(P), len(s))
        pk = np.zeros_like(F, bool)
        pk[:, 1:-1] = (F[:, 1:-1] >= F[:, :-2]) & (F[:, 1:-1] > F[:, 2:]) & (F[:, 1:-1] > rd.LEVEL)
        out_s = np.where(pk & (s >= 4.0), s, np.inf).min(1)
        in_s = np.where(pk & (s <= -4.0), s, -np.inf).max(1)
        best = np.where(win[None], rise, -np.inf)
        j = np.argmax(best, 1)
        o = np.where(best[np.arange(len(P)), j] > 0, s[j], 0.0)
        move[i, v] = np.clip(o, -np.where(np.isfinite(in_s), -in_s / 2, 8.0), np.where(np.isfinite(out_s), out_s / 2, 8.0))
    move = median_filter(np.where(vv, move, 0), 5, mode="nearest")
    out = G.copy()
    for i in range(len(G)):
        v = vv[i]
        if v.sum() >= 5:
            P = G[i, v, :2].astype(np.float64)
            out[i, v, :2] = (P + move[i, v, None] * outward(P, sense)).astype(np.float32)
    return out


def build(folder, turn, zs, step, sense, scan, smap):
    """All steps for one turn. Returns points and row heights, or (None, None)."""
    G, zr = grid(folder, turn, zs)
    if G is None:
        return None, None
    G = repair(G, step)
    if not (G[..., 2] > 0).any():
        return None, None
    G, znew = densify(G, zr)
    if scan is not None:
        G = place(G, znew, sense, scan, smap)
    return (G[:, ::-1] if sense < 0 else G), znew
