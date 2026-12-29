"""Carry the turn numbers from plane to plane, then check every plane against the planes above and below it.

Every ridge pixel gets phi = angle + 2 pi * turn, one number that grows steadily from the centre of the roll outward.
"""
import json
import os
from collections import Counter, defaultdict

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from . import ridges as rd
from .core import TAU, agreement, clean_turns, number_plane, pieces

REACH = 3.0      # voxels: how far a sheet may move between two planes
KEEP = 0.6       # a piece whose evidence agrees less than this hands nothing on


def angle(x, y, c, sense):
    return (sense * np.arctan2(y - c[1], x - c[0])) % TAU


def crossings(ridge, lab, nx, ny, f, H, grid=24, steps=220):
    """Lists of the pieces met one after the other on many short walks across the layers."""
    gy, gx = np.mgrid[grid // 2:H:grid, grid // 2:H:grid]
    Q0 = np.stack([gx.ravel(), gy.ravel()], 1).astype(float)
    near = map_coordinates(gaussian_filter(ridge.astype(np.float32), 6), [Q0[:, 1], Q0[:, 0]], order=1) > 0.02
    Q0 = Q0[(f[Q0[:, 1].astype(int), Q0[:, 0].astype(int)] < 0.3) & near]

    def normal(Q):
        g = np.stack([map_coordinates(m, [Q[:, 1], Q[:, 0]], order=1) for m in (nx, ny)], 1)
        return g / (np.linalg.norm(g, axis=1, keepdims=True) + 1e-9)
    both = []
    for sgn in (1, -1):
        Q, D = Q0.copy(), sgn * normal(Q0)
        outside, alive, S = np.full(len(Q), 3), np.ones(len(Q), bool), [[] for _ in Q]
        for _ in range(steps):
            ix = np.clip(Q[:, 0].round().astype(int), 0, H - 1)
            iy = np.clip(Q[:, 1].round().astype(int), 0, H - 1)
            on = ridge[iy, ix]
            for j in np.flatnonzero(alive & on & (outside >= 2)):
                S[j].append(int(lab[iy[j], ix[j]]))
            outside = np.where(on, 0, outside + 1)
            g = normal(Q)
            g *= np.sign(np.sum(g * D, 1, keepdims=True) + 1e-9)
            D = 0.7 * D + 0.3 * g
            D /= np.linalg.norm(D, axis=1, keepdims=True)
            Q = Q + 0.7 * D
            alive &= (Q > 2).all(1) & (Q < H - 3).all(1)
        both.append(S)
    out = []
    for inward, outward in zip(both[1], both[0]):
        seq = []
        for s in list(reversed(inward)) + outward:
            if not seq or seq[-1] != s:
                seq.append(s)
        if sum(s > 0 for s in seq) >= 2:
            out.append(seq)
    return out


def solve_plane(plane, x0, y0, c, sense, sources):
    """Number one plane. sources = [((x, y, phi), weight), ...] from neighbouring planes; c = centre in the plane."""
    H = plane.shape[0]
    f = rd.smooth(plane)
    ridge, coherence, nx, ny = rd.ridge_map(f, rd.tensor(f))
    yy, xx = np.mgrid[0:H, 0:H]
    tg = angle(xx, yy, c, sense)
    lab, nl = pieces(ridge, coherence, (tg < 0.004) | (tg > TAU - 0.004))
    skeleton = rd.thin(lab > 0)
    ys, xs = np.nonzero(skeleton)
    sg = lab[ys, xs]
    # evidence 1: the numbers of the neighbouring planes, straight above or below
    votes = defaultdict(Counter)
    for (px, py, pphi), w in sources:
        d, i = cKDTree(np.stack([px - x0, py - y0], 1)).query(np.stack([xs, ys], 1), distance_upper_bound=REACH)
        hit = np.isfinite(d)
        for s, m in zip(sg[hit], np.round((pphi[i[hit]] - tg[ys[hit], xs[hit]]) / TAU).astype(int)):
            votes[int(s)][int(m)] += w
    edges = [(-1, s, m, float(n)) for s, C in votes.items() for m, n in C.items()]
    # evidence 2: ends that face each other are one sheet
    for a, b, xa, ya, xb, yb in rd.same_sheet_links(rd.ends(lab, skeleton)):
        edges.append((a, b, int(np.round((tg[int(ya), int(xa)] - tg[int(yb), int(xb)]) / TAU)), 20.0))
    # evidence 3: the next sheet across is the next turn
    seqs = crossings(ridge, lab, nx, ny, f, H)
    M = {s: C.most_common(1)[0][0] for s, C in votes.items()}
    M[-1] = 0
    for _ in range(3):
        across = Counter()
        for sq in seqs:
            pairs = [(p, q) for p, q in zip(sq[:-1], sq[1:]) if p > 0 and q > 0]
            way = int(np.sign(sum(np.sign(M[q] - M[p]) for p, q in pairs if p in M and q in M)))
            if way:
                for p, q in pairs:
                    across[(p, q, way)] += 1
        E = edges + [(p, q, d, float(n)) for (p, q, d), n in across.items()]
        M = rd.solve_turns(M, E)
        M[-1] = 0
    agree = agreement(M, E)
    turn = np.array([M.get(s, -9999) if s else -9999 for s in range(nl + 1)])
    pur = np.array([agree.get(s, 0.0) if s in M else 0.0 for s in range(nl + 1)], np.float32)
    anchor = np.array([votes[s].get(int(turn[s]), 0) / sum(votes[s].values()) if s in votes else 0.0 for s in range(nl + 1)],
                      np.float32)
    k = turn[sg] > -9999
    xs, ys, sg = xs[k], ys[k], sg[k]
    return dict(x=xs + x0, y=ys + y0, turn=turn[sg], agree=pur[sg], anchor=anchor[sg], phi=tg[ys, xs] + TAU * turn[sg],
                c=np.asarray(c) + [x0, y0])


def seed(planes, zs, log=print):
    """Take the plane whose centre is most open: the most clean turns before the first unclear contact."""
    best = None
    for z in zs:
        a, x0, y0 = planes.get(z)
        f = rd.smooth(a)
        J = rd.tensor(f)
        c = np.array(planes.centre(z)) - [x0, y0]
        for ray in (90.0, 0.0, 180.0, 270.0):
            for k in (2, 1, 3):
                ref = clean_turns(f, J, c, planes.R, ray, k)
                if ref and (best is None or ref["n"] > best[1]["n"]):
                    best = (z, ref, f, J, c, x0, y0)
            if best and best[0] == z and best[1]["n"] >= 6:
                break
        log(f"seed plane z {z}: best so far {best[1]['n'] if best else 0} clean turns at z {best[0] if best else '-'}")
        if best and best[1]["n"] >= 8:
            break
    if best is None or best[1]["n"] < 3:
        raise SystemExit("No plane with three clean turns round the centre line. Try other --seed-z heights.")
    z, ref, f, J, c, x0, y0 = best
    x, y, phi = number_plane(f, J, c, planes.R, ref)
    return z, ref["sense"], ref["n"], (x + x0, y + y0, phi)


def _load(path, z):
    f = os.path.join(path, f"z{z:05d}.npz")
    if not os.path.exists(f):
        return None
    d = dict(np.load(f))
    g = d["agree"] >= KEEP
    return (d["x"][g].astype(float), d["y"][g].astype(float), d["phi"][g]), d


def sweep(planes, z_seed, sense, start, zs, out, log=print):
    """Pass 1: from the seed plane up, then down."""
    os.makedirs(out, exist_ok=True)
    for way in ([z for z in zs if z >= z_seed], [z for z in reversed(zs) if z < z_seed]):
        before = start
        for z in way:
            if not os.path.exists(os.path.join(out, f"z{z:05d}.npz")):
                a, x0, y0 = planes.get(z)
                r = solve_plane(a, x0, y0, np.array(planes.centre(z)) - [x0, y0], sense, [(before, 1.0)])
                np.savez_compressed(os.path.join(out, f"z{z:05d}.npz"), **r)
                log(f"pass 1 z {z}: {len(r['x'])} line pixels, evidence agrees on {np.mean(r['agree'] >= .7):.2f}")
            before = _load(out, z)[0]


def check(planes, sense, zs, step, first, out, log=print):
    """Pass 2: number every plane again from the planes on both sides; 'stable' = both passes give the same turn."""
    os.makedirs(out, exist_ok=True)
    for z in zs:
        f = os.path.join(out, f"z{z:05d}.npz")
        if os.path.exists(f):
            continue
        near = [(_load(first, z + k * step), w) for k, w in ((-2, .5), (-1, 1.), (1, 1.), (2, .5))]
        near = [(r[0], w) for r, w in near if r]
        mine = _load(first, z)
        if not near or mine is None:
            continue
        a, x0, y0 = planes.get(z)
        r = solve_plane(a, x0, y0, np.array(planes.centre(z)) - [x0, y0], sense, near)
        d1 = mine[1]
        dd, i = cKDTree(np.stack([d1["x"], d1["y"]], 1)).query(np.stack([r["x"], r["y"]], 1), distance_upper_bound=1.0)
        same = np.isfinite(dd) & (d1["turn"][np.minimum(i, len(d1["turn"]) - 1)] == r["turn"])
        r["stable"] = same & (r["anchor"] >= 0.8)
        np.savez_compressed(f, **r)
        log(f"pass 2 z {z}: stable {r['stable'].mean():.2f}")
