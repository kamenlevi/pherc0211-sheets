#!/usr/bin/env python3
"""Number the turns of a scroll and lay one surface per turn, with a trust table.

  python sheets.py run --config configs/PHerc0211.json --z0 8640 --z1 8768 --radius 500 --out out/
  python sheets.py join data/ 20 --out T20            put all areas of one turn back into one surface
  python sheets.py strips turn_numbers/strips_AB/z06720.npz   the traced strips and their turn numbers
  python sheets.py compare SURFACE OTHER_SURFACE ...  how far apart are two sets of surfaces?
"""
import argparse
import csv
import json
import os
import sys
import time
import urllib.request
import warnings

import numpy as np
from scipy.spatial import cKDTree

from spiral import planes, surface, tifxyz, trust, volume

COLUMNS = ["area", "turn", "z_first", "z_last", "half", "cm2", "passes", "fails_on", "points",
           "crowding", "jumps", "on_map", "double", "peak"]


def fetch(path, folder):
    if not path.startswith("http"):
        return path
    f = os.path.join(folder, path.rsplit("/", 1)[1])
    if not os.path.exists(f):
        with urllib.request.urlopen(path, timeout=60) as r, open(f, "wb") as o:
            o.write(r.read())
    return f


def run(a):
    cfg = json.load(open(a.config)) if a.config else {}
    here = os.path.dirname(os.path.abspath(a.config)) if a.config else "."

    def pick(key):
        v = getattr(a, key) or cfg.get(key)
        if v and not v.startswith("http") and not getattr(a, key):
            v = os.path.join(here, v)
        return v
    if not pick("surface_map") or not pick("centre_line"):
        sys.exit("Give --config, or --surface-map and --centre-line.")
    um = a.voxel_um or cfg.get("voxel_um") or 9.362
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(*s):
        print(f"[{time.time() - t0:5.0f} s]", *s, flush=True)
    smap = volume.Volume(pick("surface_map"), a.cache)
    scan = volume.Volume(pick("scan"), a.cache) if pick("scan") else None
    centre = volume.centre_line(fetch(pick("centre_line"), a.out))
    zs = list(range(a.z0, a.z1 + 1, a.step))
    if a.seed_z:
        tries = [min(zs, key=lambda z: abs(z - s)) for s in a.seed_z]
    else:
        tries = [zs[int(i)] for i in np.linspace(0, len(zs) - 1, min(5, len(zs))).round()]
    window = volume.Planes(smap, centre, a.radius, zs)
    seed_file = os.path.join(a.out, "seed.npz")
    if os.path.exists(seed_file):
        d = np.load(seed_file)
        z, sense, start = int(d["z"]), int(d["sense"]), (d["x"], d["y"], d["phi"])
    else:
        z, sense, n, start = planes.seed(window, tries, log)
        np.savez_compressed(seed_file, z=z, sense=sense, clean_turns=n, x=start[0], y=start[1], phi=start[2])
        log(f"seed: z {z}, {n} clean turns, the turns run {'anti-clockwise' if sense > 0 else 'clockwise'} (y down)")
    first, second = os.path.join(a.out, "pass1"), os.path.join(a.out, "pass2")
    planes.sweep(window, z, sense, start, zs, first, log)
    planes.check(window, sense, zs, a.step, first, second, log)
    if a.turns:
        lo, hi = map(int, a.turns.split(":"))
    else:
        d = np.load(os.path.join(second, f"z{z:05d}.npz"))
        t = np.floor(d["phi"][d["stable"]] / planes.TAU).astype(int)
        cnt = np.bincount(t[t >= 0])
        good = np.flatnonzero(cnt >= 200)
        lo, hi = int(good.min()), int(good.max())
    if scan is None:
        log("no scan given: the surfaces stay on the surface map, and there is no trust table")
    got, heights = {}, {}
    for t in range(lo, hi + 1):
        G, zr = surface.build(second, t, zs, a.step, sense, scan, smap)
        if G is None:
            continue
        got[t], heights[t] = G, zr
        meta = dict(scale=[1 / surface.CELL, 0.25], turn=t, first_row_z=float(zr[0]), row_step_z=4,
                    source=cfg.get("name", ""), method="sheets.py")
        tifxyz.write(os.path.join(a.out, "surfaces", f"T{t:03d}"), G, meta)
        log(f"turn {t}: {tifxyz.area_cm2(G, um):.2f} cm2")
    if scan is not None and got:
        table(got, heights, centre, sense, scan, smap, um, a, log)
    if smap.crop is None and smap.missing + (scan.missing if scan else 0):
        log(f"note: {smap.missing + (scan.missing if scan else 0)} blocks are not stored in the public data; they were read as empty")


def table(got, heights, centre, sense, scan, smap, um, a, log):
    rows, cuts = [], list(range(a.z0, a.z1, a.block)) + [a.z1 + 1]
    for t, G in got.items():
        for z0, z1 in zip(cuts[:-1], cuts[1:]):
            zz = [z for z in range(z0, z1) if z % 16 == 0] if z1 - z0 < 512 else trust.area_rows(z0, z1)
            for h, m in enumerate(trust.measure(got, heights, t, zz, centre, sense, scan, smap)):
                bad = trust.failures(m)
                cut = cut_area(G, heights[t], centre, sense, z0, z1, h)
                rows.append(dict(m, area=f"T{t:03d}_z{z0:05d}_{'ab'[h]}", turn=t, z_first=z0, z_last=z1 - 1, half="ab"[h],
                                 cm2=round(tifxyz.area_cm2(cut, um), 3), passes="no" if bad else "yes", fails_on=" ".join(bad)))
    write_table(os.path.join(a.out, "trust.tsv"), rows, COLUMNS)
    ok = [r for r in rows if r["passes"] == "yes"]
    log(f"trust: {len(ok)} of {len(rows)} areas pass, {sum(r['cm2'] for r in ok):.1f} of {sum(r['cm2'] for r in rows):.1f} cm2")


def cut_area(G, zr, centre, sense, z0, z1, half):
    """The points of G between two heights in one half turn; everything else is set to -1. Shape is kept."""
    zr = np.asarray(zr, float)
    cx, cy = centre(zr)
    ang = (sense * np.arctan2(G[..., 1] - cy[:, None], G[..., 0] - cx[:, None])) % (2 * np.pi)
    keep = (G[..., 2] > 0) & ((zr >= z0) & (zr < z1))[:, None] & ((ang >= np.pi) == bool(half))
    return np.where(keep[..., None], G, -1).astype(np.float32)


def write_table(path, rows, columns):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, columns, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) and k != "cm2" else v) for k, v in r.items()})


def join(a):
    parts = []
    for sub in ("clean", "rest"):
        d = os.path.join(a.data, sub)
        for n in sorted(os.listdir(d)) if os.path.isdir(d) else []:
            if n.startswith(f"T{a.turn:03d}_"):
                m = tifxyz.read_meta(os.path.join(d, n))
                parts.append((m["place_in_turn"], tifxyz.read(os.path.join(d, n)), sub, m))
    if a.clean_only:
        parts = [p for p in parts if p[2] == "clean"]
    if not parts:
        sys.exit("no pieces of this turn here; are the zips from the release page unpacked? (see README)")
    H, W = max(p[0][0] + p[1].shape[0] for p in parts), max(p[0][1] + p[1].shape[1] for p in parts)
    G = np.full((H, W, 3), -1, np.float32)
    for (i, j), P, _, _ in parts:
        v = P[..., 2] > 0
        G[i:i + P.shape[0], j:j + P.shape[1]][v] = P[v]
    tifxyz.write(a.out, G, dict(scale=parts[0][3]["scale"], turn=a.turn))
    print(f"{len(parts)} areas joined, {tifxyz.area_cm2(G, a.voxel_um):.2f} cm2 -> {a.out}")


def strips(a):
    """List the traced strips of one file, or write some or all of them as tifxyz for VC3D."""
    d = np.load(a.file)
    pick = np.ones(len(d["place"]), bool)
    if a.number is not None:
        pick &= np.arange(len(pick)) == a.number
    if a.turn is not None:
        pick &= d["turn"] == a.turn
    if a.grade:
        pick &= d["grade"] == a.grade
    if a.number is None and a.turn is None and not a.all and not a.together:
        for i in np.flatnonzero(pick):
            o, h, w = d["place"][i]
            print(f"{i:5d}  turn {d['turn'][i]:4d}{' (own zero)' if d['own_zero'][i] else ''}  grade {d['grade'][i]:2s}  "
                  f"{d['cm2'][i]:6.3f} cm2  {h} x {w} points")
        return
    X = np.cumsum(d["steps"].astype(np.int64), 0) % 65536
    unit, grids = os.path.basename(a.file)[:-4], []
    for i in np.flatnonzero(pick):
        o, h, w = d["place"][i]
        P = X[o:o + h * w].reshape(h, w, 3)
        G = np.where(P[..., 2:] == 65535, -1, P / 8 + [0, 0, int(d["z_base"])]).astype(np.float32)
        if a.together:
            grids.append(G)
            continue
        name = f"{unit}_strip{i:05d}"
        tifxyz.write(os.path.join(a.out, name), G, dict(scale=[0.125, 0.125], turn=int(d["turn"][i]), grade=str(d["grade"][i])))
        print(os.path.join(a.out, name), "turn", d["turn"][i], "grade", d["grade"][i])
    if grids:
        folder = os.path.join(a.out, f"{unit}_{a.grade or os.path.basename(os.path.dirname(os.path.abspath(a.file)))}")
        tifxyz.write(folder, tifxyz.side_by_side(grids), dict(scale=[0.125, 0.125]))
        print(f"{len(grids)} strips in one surface -> {folder}")


def fine_points(folder, spacing=2.0):
    """Points of a surface about every 2 voxels, by filling each cell whose four corners are valid."""
    G = tifxyz.read(folder)
    v = G[..., 2] > 0
    q = v[:-1, :-1] & v[1:, :-1] & v[:-1, 1:] & v[1:, 1:]
    A, B, C, D = G[:-1, :-1][q], G[1:, :-1][q], G[:-1, 1:][q], G[1:, 1:][q]
    if not len(A):
        return np.zeros((0, 3)), G[v]
    n = int(np.clip(np.ceil(np.median(np.linalg.norm(B - A, axis=1)) / spacing), 1, 20))
    f = np.arange(n) / n
    return np.concatenate([A * (1 - s) * (1 - t) + B * s * (1 - t) + C * (1 - s) * t + D * s * t for s in f for t in f]), G[v]


def compare(a):
    """For every point of the first surface: the distance to the nearest point of the others."""
    P = fine_points(a.first, 4.0)[0]
    Q = np.concatenate([fine_points(f)[0] for f in a.others])
    lo, hi = P.min(0) - 20, P.max(0) + 20
    Q = Q[((Q > lo) & (Q < hi)).all(1)]
    if not len(Q):
        sys.exit("the surfaces do not meet")
    d = cKDTree(Q).query(P, distance_upper_bound=50)[0]
    print(f"{len(P)} points of {a.first}: within 4 voxels {np.mean(d <= 4):.3f}, within 8 {np.mean(d <= 8):.3f}, "
          f"median {np.median(d):.2f} voxels, nothing within 50: {np.mean(~np.isfinite(d)):.3f}")


def main():
    warnings.filterwarnings("ignore", "All-NaN slice")        # places left open are NaN on purpose
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(dest="what", required=True)
    r = s.add_parser("run", help="number the turns and lay the surfaces")
    r.add_argument("--config", help="JSON with the addresses below; see configs/")
    r.add_argument("--surface-map", help="public surface map, one level of a zarr (folder or address)")
    r.add_argument("--centre-line", help="centre line (umbilicus) JSON")
    r.add_argument("--scan", help="the scan itself, same grid; for fine placement and trust")
    r.add_argument("--voxel-um", type=float)
    r.add_argument("--z0", type=int, required=True)
    r.add_argument("--z1", type=int, required=True)
    r.add_argument("--step", type=int, default=8, help="voxels between two planes (8)")
    r.add_argument("--radius", type=int, default=1500, help="half width of the window round the centre line (1500)")
    r.add_argument("--seed-z", type=int, nargs="*", help="heights to try as the starting plane")
    r.add_argument("--turns", help="first:last, for example 5:20 (default: all that are found)")
    r.add_argument("--block", type=int, default=1709, help="height of one area in the trust table (1709 = 16 mm)")
    r.add_argument("--out", required=True)
    r.add_argument("--cache", help="folder that keeps downloaded blocks for the next run")
    r.set_defaults(go=run)
    j = s.add_parser("join", help="put the areas of one turn back together")
    j.add_argument("data")
    j.add_argument("turn", type=int)
    j.add_argument("--out", required=True)
    j.add_argument("--clean-only", action="store_true")
    j.add_argument("--voxel-um", type=float, default=9.362)
    j.set_defaults(go=join)
    t = s.add_parser("strips", help="list the traced strips in one file, or write them out for VC3D")
    t.add_argument("file", help="turn_numbers/strips_AB/zNNNNN.npz, or strips_A2, strips_C")
    t.add_argument("--number", type=int, help="write this one strip")
    t.add_argument("--turn", type=int, help="write all strips with this turn number")
    t.add_argument("--grade", help="only strips of this grade")
    t.add_argument("--all", action="store_true", help="write every strip as a surface of its own")
    t.add_argument("--together", action="store_true", help="write all of them as one surface, laid side by side with gaps")
    t.add_argument("--out", default="strips_out")
    t.set_defaults(go=strips)
    c = s.add_parser("compare", help="distance between surfaces")
    c.add_argument("first")
    c.add_argument("others", nargs="+")
    c.set_defaults(go=compare)
    a = p.parse_args()
    a.go(a)


if __name__ == "__main__":
    main()
