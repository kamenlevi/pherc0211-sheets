"""Find the thin lines of papyrus in one plane of the surface map, their direction, and how their pieces join."""
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

LEVEL = 0.35           # a smoothed surface-map value above this counts as papyrus
MIN_COHERENCE = 0.55   # below this the local direction is unclear
MIN_PIXELS = 15        # shorter pieces are dropped


def smooth(plane, sigma=1.5):
    return gaussian_filter((plane > 0).astype(np.float32), sigma)


def sample(f, p):
    """Values of f at points p (n, 2), given as (x, y)."""
    return map_coordinates(f, [p[:, 1], p[:, 0]], order=1, mode="constant", cval=0.0)


def tensor(f, s=3.0):
    gy, gx = np.gradient(f)
    return gaussian_filter(gx * gx, s), gaussian_filter(gx * gy, s), gaussian_filter(gy * gy, s)


def ridge_map(f, J):
    """Ridge pixels, coherence, and the unit normal of the sheet at every pixel."""
    a, b, c = J
    th = 0.5 * np.arctan2(2 * b, a - c)
    nx, ny = np.cos(th), np.sin(th)
    coherence = np.sqrt((a - c) ** 2 + 4 * b * b) / (a + c + 1e-9)
    H, W = f.shape
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    ahead = map_coordinates(f, [yy + ny, xx + nx], order=1)
    behind = map_coordinates(f, [yy - ny, xx - nx], order=1)
    return (f > LEVEL) & (f >= ahead) & (f >= behind), coherence, nx.astype(np.float32), ny.astype(np.float32)


def peaks(v):
    m = np.zeros_like(v, bool)
    m[1:-1] = (v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:]) & (v[1:-1] > LEVEL)
    return m


def thin(mask):
    """Zhang-Suen thinning to one-pixel lines."""
    I = mask.astype(np.uint8).copy()

    def around(I):
        P = np.pad(I, 1)
        return [P[0:-2, 1:-1], P[0:-2, 2:], P[1:-1, 2:], P[2:, 2:], P[2:, 1:-1], P[2:, 0:-2], P[1:-1, 0:-2], P[0:-2, 0:-2]]
    for _ in range(40):
        changed = 0
        for half in (0, 1):
            n = around(I)
            B = sum(n)
            ring = n + [n[0]]
            A = sum(((ring[i] == 0) & (ring[i + 1] == 1)).astype(np.uint8) for i in range(8))
            if half == 0:
                c1, c2 = n[0] * n[2] * n[4], n[2] * n[4] * n[6]
            else:
                c1, c2 = n[0] * n[2] * n[6], n[0] * n[4] * n[6]
            m = (I == 1) & (B >= 2) & (B <= 6) & (A == 1) & (c1 == 0) & (c2 == 0)
            changed += int(m.sum())
            I[m] = 0
        if not changed:
            break
    return I.astype(bool)


def ends(lab, skeleton):
    """End points of the pieces with the direction they point in: rows (x, y, piece, dx, dy)."""
    L = np.where(skeleton, lab, 0)
    same = np.zeros(L.shape, np.int32)
    P = np.pad(L, 1)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx:
                same += (P[1 + dy:P.shape[0] - 1 + dy, 1 + dx:P.shape[1] - 1 + dx] == L) & (L > 0)
    ey, ex = np.nonzero((L > 0) & (same == 1))
    es = L[ey, ex]
    ys, xs = np.nonzero(L > 0)
    tree = cKDTree(np.stack([xs, ys], 1))
    lv = L[ys, xs]
    out = []
    for x, y, s in zip(ex, ey, es):
        idx = [i for i in tree.query_ball_point([x, y], 8.0) if lv[i] == s]
        if len(idx) < 4:
            continue
        Q = np.stack([xs[idx], ys[idx]], 1).astype(float)
        mu = Q.mean(0)
        d = np.linalg.svd(Q - mu)[2][0]
        if d @ (np.array([x, y]) - mu) < 0:
            d = -d
        out.append((x, y, s, d[0], d[1]))
    return np.array(out, float)


def same_sheet_links(E, max_gap=14.0, max_angle=35.0, max_side=3.0):
    """Pairs of ends that face each other across a small gap: most likely one sheet with a hole in the map."""
    if len(E) == 0:
        return []
    ca = np.cos(np.radians(max_angle))
    out = []
    for i, j in cKDTree(E[:, :2]).query_pairs(max_gap):
        a, b = E[i], E[j]
        if a[2] == b[2] or a[3:5] @ (-b[3:5]) < ca:
            continue
        v = b[:2] - a[:2]
        dist = np.linalg.norm(v)
        if dist > 0.5 and ((v / dist) @ a[3:5] < ca or abs(v[0] * a[4] - v[1] * a[3]) > max_side):
            continue
        out.append((int(a[2]), int(b[2]), a[0], a[1], b[0], b[1]))
    return out


def solve_turns(start, edges, rounds=30):
    """Give each piece a whole turn number so that the weighted differences along the edges fit best.

    edges: (a, b, d, w) says "turn(b) - turn(a) = d" with weight w. Repeated weighted medians until nothing changes.
    """
    from collections import defaultdict
    nb = defaultdict(list)
    for a, b, d, w in edges:
        nb[b].append((a, d, w))
        nb[a].append((b, -d, w))
    M = dict(start)
    for _ in range(rounds):
        changed = 0
        for s, lst in nb.items():
            vals = [M[o] + d for o, d, w in lst if o in M]
            if not vals:
                continue
            ws = np.array([w for o, d, w in lst if o in M], float)
            vals = np.array(vals)
            u = np.unique(vals)
            best = int(u[np.argmin([(ws * np.abs(vals - x)).sum() for x in u])])
            if M.get(s) != best:
                M[s] = best
                changed += 1
        if not changed:
            break
    return M
