"""Number the turns of ONE plane, starting from the open centre of the roll.

1. follow the innermost sheet around the centre line, turn after turn, until the first unclear contact;
2. from the last clean turn walk outward across the layers and count them;
3. settle the counts of all pieces against each other (ridges.solve_turns).
The result seeds the sweep through the height of the scroll (planes.py).
"""
from collections import Counter, defaultdict

import numpy as np
from scipy.ndimage import label, map_coordinates
from scipy.spatial import cKDTree

from . import ridges as rd

TAU = 2 * np.pi
FULL = np.ones((3, 3))


def sheet_direction(J, p):
    a, b, c = [rd.sample(j, p[None])[0] for j in J]
    th = 0.5 * np.arctan2(2 * b, a - c)
    n = np.array([np.cos(th), np.sin(th)])
    return np.array([-n[1], n[0]]), np.sqrt((a - c) ** 2 + 4 * b * b) / (a + c + 1e-9)


def orient(t, before, p, c, sense):
    d = float(t @ before)
    if abs(d) >= 0.3:
        return t if d > 0 else -t
    rv = p - c
    return t if np.sign(rv[0] * t[1] - rv[1] * t[0]) == sense else -t


def snap(f, q, n, tol, step=0.5):
    """Signed distance along n to the nearest ridge within tol, or NaN."""
    s = np.arange(-tol, tol + 1e-6, step)
    v = rd.sample(f, q[None] + s[:, None] * n[None])
    j = np.flatnonzero(rd.peaks(v))
    if not len(j):
        return np.nan
    a, b, c = v[j - 1], v[j], v[j + 1]
    den = a - 2 * b + c
    with np.errstate(all="ignore"):
        d = np.where(np.abs(den) > 1e-6, 0.5 * (a - c) / den, 0.0).clip(-.5, .5)
    x = s[j] + d * step
    return x[np.argmin(np.abs(x))]


def look_ahead(f, p, T):
    """Nearly straight on: the next ridge at 3, 6, 10 or 15 voxels, for small holes in the map."""
    a0 = np.arctan2(T[1], T[0])
    th = a0 + np.radians(np.linspace(-100, 100, 101))
    for r in (3, 6, 10, 15):
        Q = p[None] + r * np.stack([np.cos(th), np.sin(th)], 1)
        i = np.flatnonzero(rd.peaks(rd.sample(f, Q)))
        if len(i):
            return Q[i[np.argmin(np.abs(th[i] - a0))]]
    return None


def ridges_along(f, q, n, smax, smin=1.5):
    s = np.arange(smin, smax, 0.5)
    return s[rd.peaks(rd.sample(f, q[None] + s[:, None] * n[None]))]


class Path:
    """The line followed so far, with a quick test 'is q close to an EARLIER part of it?'."""

    def __init__(self, p):
        self.P, self.tree, self.nt = [p.copy()], None, 0

    def near(self, q, r, skip):
        n = len(self.P) - skip
        if n <= 0:
            return False
        if self.tree is None or n - self.nt > 50:
            self.tree, self.nt = cKDTree(np.array(self.P[:n])), n
        if np.isfinite(self.tree.query(q, distance_upper_bound=r)[0]):
            return True
        return n > self.nt and bool((np.hypot(*(np.array(self.P[self.nt:n]) - q).T) < r).any())


def follow(f, J, p, T, c, sense, rmax, turns, guards=True, ds=2.0, tol=4.0):
    """Follow one sheet. Returns points, flags (0 fine, 1 gap, 2 looked ahead, 3/4 corrected, 5 unclear contact), angle."""
    path, flags, phi, bad = Path(p), [0], 0.0, 0
    prev = np.arctan2(p[1] - c[1], p[0] - c[0])
    skip = int(60.0 / ds)
    for it in range(75000):
        P = path.P[-1]
        t, coh = sheet_direction(J, P)
        t = orient(t, T, P, c, sense) if coh > .2 else T
        T = 0.5 * T + 0.5 * t
        T = T / np.linalg.norm(T)
        n = np.array([-T[1], T[0]])
        out = -sense * n
        q, fl = P + ds * T, 0
        o = snap(f, q, n, tol)
        if np.isfinite(o):
            q = q + o * n
        else:
            q2 = look_ahead(f, P, T)
            if q2 is None:
                fl = 1
            else:
                fl, T = 2, (q2 - P) / np.linalg.norm(q2 - P)
                q = q2
        if guards and it > skip:
            if path.near(q, 3.0, skip):                       # fell back onto the turn inside: move one sheet out
                fl = 5
                for s in ridges_along(f, q, out, 30.0):
                    if not path.near(q + s * out, 3.0, skip):
                        q, fl = q + s * out, 3
                        break
            else:                                             # jumped over a sheet: move one sheet in
                r = ridges_along(f, q, -out, 30.0)
                if len(r) >= 2 and not path.near(q - r[0] * out, 3.0, skip) and path.near(q - r[1] * out, 3.0, skip):
                    q, fl = q - r[0] * out, 4
        bad = bad + 1 if fl in (1, 5) else 0
        if not guards and bad * ds > 30:
            break
        flags.append(fl)
        path.P.append(q)
        if bad * ds > 40:
            break
        a = np.arctan2(q[1] - c[1], q[0] - c[0])
        phi += (a - prev + np.pi) % TAU - np.pi
        prev = a
        if abs(phi) > turns * TAU or np.hypot(*(q - c)) > rmax:
            break
    return np.array(path.P), np.array(flags), phi


def clean_turns(f, J, c, R, ray_deg=90.0, k=2, max_turns=30):
    """Start on the k-th ridge along a ray from the centre; keep the whole turns before the first unclear contact."""
    ang = np.radians(ray_deg)
    ray = np.array([np.cos(ang), np.sin(ang)])
    r = np.arange(0, R - 20, 0.5)
    m = r[rd.peaks(rd.sample(f, c + r[:, None] * ray[None]))]
    if len(m) <= k:
        return None
    p, best = c + m[k] * ray, None
    for sgn in (1, -1):                                       # the way round that leads outward
        t = sgn * np.array([-np.sin(ang), np.cos(ang)])
        rv = p - c
        sense = np.sign(rv[0] * t[1] - rv[1] * t[0])
        P, _, phi = follow(f, J, p, t, c, sense, R - 30, 1.0, guards=False)
        far = np.hypot(*(P[-1] - c))
        if abs(phi) > 6 and (best is None or far > best[0]):
            best = (far, t, sense)
    if best is None:
        return None
    sense = best[2]
    P, fl, _ = follow(f, J, p, best[1], c, sense, R - 30, max_turns)
    th = np.unwrap(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))
    phi = (th - th[0]) * sense
    first = np.flatnonzero(np.isin(fl, (3, 5)))
    stop = first[0] if len(first) else len(P)
    n = int(np.floor(phi[stop - 1] / TAU - 0.25))
    if n < 1:
        return None
    keep = phi <= n * TAU
    return dict(points=P[keep], phi=phi[keep], n=n, sense=int(sense), th0=float(th[0]))


def pieces(ridge, coherence, seam):
    lab, nl = label(ridge & (coherence >= rd.MIN_COHERENCE) & ~seam, structure=FULL)
    cnt = np.bincount(lab.ravel(), minlength=nl + 1)
    small = cnt < rd.MIN_PIXELS
    small[0] = True
    lab[small[lab]] = 0
    return lab, nl


def number_plane(f, J, c, R, ref):
    """Turn number of every piece of one plane, counted outward from the clean turns `ref`."""
    sense, th0, H = ref["sense"], ref["th0"], 2 * R
    ridge, coherence, nx, ny = rd.ridge_map(f, J)
    outer = ref["phi"] >= (ref["n"] - 1) * TAU
    S0, phi0 = ref["points"][outer], ref["phi"][outer]

    def rel(x, y):
        return (sense * (np.arctan2(y - c[1], x - c[0]) - th0)) % TAU
    yy, xx = np.mgrid[0:H, 0:H]
    rp = rel(xx, yy)
    # drop short pieces, cut at the ray where the angle starts again, drop short pieces again
    lab, _ = pieces(ridge, coherence, np.zeros_like(ridge))
    seam = (rp < 0.004) | (rp > TAU - 0.004)
    lab, nl = pieces(lab > 0, np.ones_like(coherence), seam)
    tang = np.gradient(S0, axis=0)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    nrm = np.stack([-tang[:, 1], tang[:, 0]], 1)
    nrm *= np.sign(np.sum(nrm * (S0 - c), 1, keepdims=True).mean())
    # walk outward along the normals; write down every ridge that is crossed
    Q, D = S0 + 3.0 * nrm, nrm.copy()
    outside, alive = np.full(len(Q), 3, np.int64), np.ones(len(Q), bool)
    thq, dth, arc, ev = np.arctan2(Q[:, 1] - c[1], Q[:, 0] - c[0]), np.zeros(len(Q)), np.zeros(len(Q)), []
    for _ in range(int(700.0 / 0.7)):
        ix = np.clip(Q[:, 0].round().astype(int), 0, H - 1)
        iy = np.clip(Q[:, 1].round().astype(int), 0, H - 1)
        ix1, iy1 = np.clip(ix + 1, 0, H - 1), np.clip(iy + 1, 0, H - 1)
        on = ridge[iy, ix] | (ridge[iy, ix1] & ridge[iy1, ix])
        idx = np.flatnonzero(alive & on & (outside >= 2))
        if len(idx):
            ev.append(np.stack([idx, arc[idx], lab[iy[idx], ix[idx]], Q[idx, 0], Q[idx, 1], dth[idx]], 1))
        outside = np.where(on, 0, outside + 1)
        g = np.stack([map_coordinates(m, [Q[:, 1], Q[:, 0]], order=1) for m in (nx, ny)], 1)
        g /= np.linalg.norm(g, axis=1, keepdims=True) + 1e-9
        g *= np.sign(np.sum(g * D, 1, keepdims=True) + 1e-9)
        D = 0.7 * D + 0.3 * g
        D /= np.linalg.norm(D, axis=1, keepdims=True)
        Q = Q + 0.7 * D
        thn = np.arctan2(Q[:, 1] - c[1], Q[:, 0] - c[0])
        dth += (thn - thq + np.pi) % TAU - np.pi
        thq = thn
        arc += 0.7
        alive &= (Q > 2).all(1) & (Q < H - 3).all(1)
    E = np.vstack(ev)
    E = E[np.lexsort((E[:, 1], E[:, 0]))]
    votes, neighbours = defaultdict(list), []
    m0 = np.round((phi0 - rel(S0[:, 0], S0[:, 1])) / TAU).astype(int)
    for sid in np.unique(E[:, 0]).astype(int):
        e = E[E[:, 0] == sid]
        if len(e) < 2:
            continue
        steps = np.diff(np.r_[0.0, e[:, 1] + 3.0])
        prev = (-1, int(m0[sid]), float(rel(S0[sid, 0], S0[sid, 1])), 0.0, 0.0)      # piece, turn, angle, arc, turned
        for j in range(len(e)):
            seg, a = int(e[j, 2]), e[j, 1] + 3.0
            if a - prev[3] < 0.45 * np.median(steps[max(0, j - 5):j + 6]) and j > 0:
                continue                                      # far closer than its neighbours: one sheet split in two
            here = float(rel(e[j, 3], e[j, 4]))
            w = 1 + int(np.round((prev[2] + sense * (e[j, 5] - prev[4]) - here) / TAU))
            if seg > 0:
                votes[seg].append((prev[0], w, prev[1]))
                if prev[0] > 0:
                    neighbours.append((prev[0], seg, w))
            prev = (seg, None, here, a, e[j, 5])
    M = {}
    for _ in range(60):
        changed = 0
        for seg, lst in votes.items():
            cand = [m + w if s == -1 else M[s] + w for s, w, m in lst if s == -1 or (s > 0 and s in M)]
            if cand:
                vals, cn = np.unique(cand, return_counts=True)
                v = int(vals[np.argmax(cn)])
                changed += M.get(seg) != v
                M[seg] = v
        if not changed:
            break
    edges = [(a, b, d, float(n)) for (a, b, d), n in Counter(neighbours).items()]
    skeleton = rd.thin(lab > 0)
    for a, b, xa, ya, xb, yb in rd.same_sheet_links(rd.ends(lab, skeleton)):
        edges.append((a, b, int(np.round((rel(xa, ya) - rel(xb, yb)) / TAU)), 20.0))
    for seg, lst in votes.items():
        edges += [(-1, seg, int(m + w), 1.0) for s, w, m in lst if s == -1]
    M[-1] = 0
    M = rd.solve_turns(M, edges)
    M[-1] = 0
    agree = agreement(M, edges)
    ys, xs = np.nonzero(rd.thin(lab > 0))
    sg = lab[ys, xs]
    good = np.array([s in M and agree.get(s, 0) >= 0.7 for s in range(nl + 1)])
    turn = np.array([M.get(s, 0) for s in range(nl + 1)])
    k = good[sg]
    xs, ys, sg = xs[k].astype(float), ys[k].astype(float), sg[k]
    phi = rel(xs, ys) + TAU * turn[sg] + sense * th0
    P = ref["points"]
    return np.r_[xs, P[:, 0]], np.r_[ys, P[:, 1]], np.r_[phi, ref["phi"] + sense * th0]


def agreement(M, edges):
    """Share of the weight at each piece that agrees with the solved numbers."""
    ok, tot = defaultdict(float), defaultdict(float)
    for a, b, d, w in edges:
        if a in M and b in M:
            for s in (a, b):
                ok[s] += w * (M[b] - M[a] == d)
                tot[s] += w
    return {s: ok[s] / tot[s] for s in tot}
