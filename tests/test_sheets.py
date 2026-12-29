"""python -m unittest discover tests      (under half a minute, no download)"""
import contextlib
import csv
import glob
import gzip
import io
import json
import os
import sys
import tempfile
import unittest
import warnings
from argparse import Namespace

import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import sheets  # noqa: E402
from spiral import core, planes, surface, tifxyz, trust, volume  # noqa: E402

R, PITCH, FIRST = 190, 14.0, 24.0


def roll(sense=1, hole=False, squash=0.8, n=4):
    """A made roll: one spiral sheet, 3 voxels thick; the scan is bright inside the sheet."""
    H = 2 * R + 40
    yy, xx = np.mgrid[0:H, 0:H].astype(float)
    x, y = xx - H / 2, (yy - H / 2) / squash
    r, th = np.hypot(x, y), (sense * np.arctan2(y, x)) % (2 * np.pi)
    turn = (r - FIRST) / PITCH - th / (2 * np.pi)
    d = np.abs(turn - np.round(turn)) * PITCH
    sheet = (d < 1.8) & (np.round(turn) >= 0) & (r < R - 12)
    if hole:
        sheet &= ~((np.abs(th - 2.0) < 0.05) & (r > 60))
    return np.repeat(sheet[None], n, 0), H / 2


def true_turn(P, mid, sense=1, squash=0.8):
    x, y = P[..., 0] - mid, (P[..., 1] - mid) / squash
    return (np.hypot(x, y) - FIRST) / PITCH - ((sense * np.arctan2(y, x)) % (2 * np.pi)) / (2 * np.pi)


class MadeRoll(unittest.TestCase):
    def setUp(self):
        warnings.filterwarnings("ignore", "All-NaN slice")

    def number(self, sense, hole):
        a, mid = roll(sense, hole)
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "m.npz")
            np.savez_compressed(f, data=np.repeat(a[:1].astype(np.uint8), 41, 0), offset=np.array([100, 0, 0]))
            win = volume.Planes(volume.Volume(f), lambda z: (mid, mid), R, range(100, 141, 8))
            z, s, n, start = planes.seed(win, [100], lambda *a: None)
            zs = list(range(100, 141, 8))
            planes.sweep(win, z, s, start, zs, d + "/1", lambda *a: None)
            planes.check(win, s, zs, 8, d + "/1", d + "/2", lambda *a: None)
            r = dict(np.load(d + "/2/z00116.npz"))
            G, zr = surface.build(d + "/2", 5, zs, 8, s, None, None)
        return s, r, G, mid

    def check_roll(self, sense, hole):
        s, r, G, mid = self.number(sense, hole)
        self.assertEqual(s, sense)
        true = true_turn(np.stack([r["x"], r["y"]], 1).astype(float), mid, sense)
        far = (r["turn"] >= 1) & (np.hypot(r["x"] - mid, (r["y"] - mid) / .8) < R - 30)
        off = np.round(r["turn"][far] - true[far])
        same = np.bincount((off - off.min()).astype(int)).max() / len(off)
        self.assertGreater(same, 0.99)                       # one constant between our count and the made one
        t = true_turn(G[G[..., 2] > 0], mid, sense)
        self.assertGreater(np.mean(np.abs(t - np.median(np.round(t))) * PITCH < 2), 0.95)

    def test_clockwise(self):
        self.check_roll(1, False)

    def test_other_way_round(self):
        self.check_roll(-1, False)

    def test_with_a_tear(self):
        self.check_roll(1, True)


class Trust(unittest.TestCase):
    """Each of the numbers must react when that very fault is planted, and only then."""

    def measure(self, shift=0.0, step=0.0, close=40.0):
        n, mid = 300, 250.0
        th = np.linspace(0.2, 2 * np.pi - 0.2, n)
        zs = np.arange(0, 64, 4)

        def ring(rad, shift=0.0, step=0.0):
            rr = np.full((len(zs), n), float(rad + shift))
            rr[:, n // 4::20] += step
            return np.stack([mid + rr * np.cos(th), mid + rr * np.sin(th), np.repeat(zs[:, None], n, 1) + 1e-6], -1)
        yy, xx = np.mgrid[0:500, 0:500]
        r = np.hypot(xx - mid, yy - mid)
        sheet = np.abs(r - 150) < 2
        with tempfile.TemporaryDirectory() as d:
            for k, v in (("m", sheet.astype(np.uint8)), ("s", (200 * np.exp(-(r - 150) ** 2 / 8)).astype(np.uint8))):
                np.savez(f"{d}/{k}.npz", data=np.repeat(v[None], 64, 0), offset=np.zeros(3, int))
            m, s = volume.Volume(d + "/m.npz"), volume.Volume(d + "/s.npz")
        return trust.measure({4: ring(150 - close), 5: ring(150, shift, step), 6: ring(190)}, {k: zs for k in (4, 5, 6)}, 5,
                             list(range(0, 64, 16)), lambda z: (mid, mid), 1, s, m)[0]

    def test_good_sheet_passes(self):
        self.assertEqual(trust.failures(self.measure()), [])

    def test_off_the_sheet(self):
        self.assertIn("on_map", trust.failures(self.measure(shift=7)))

    def test_jumps(self):
        self.assertIn("jumps", trust.failures(self.measure(step=12)))

    def test_neighbour_too_close(self):
        self.assertIn("crowding", trust.failures(self.measure(close=9)))


SHAPES = os.path.isdir(os.path.join(HERE, "data", "clean")) and os.path.isdir(os.path.join(HERE, "data", "rest"))
STRIPS = [k for k in glob.glob(os.path.join(HERE, "turn_numbers", "strips_*")) if os.path.isdir(k)]


class Files(unittest.TestCase):
    def test_volume_pads_outside(self):
        with tempfile.TemporaryDirectory() as d:
            a = np.arange(6 * 8 * 8, dtype=np.uint8).reshape(6, 8, 8)
            json.dump(dict(shape=[6, 8, 8], chunks=[4, 4, 4], dtype="|u1", fill_value=0, order="C", filters=None,
                           compressor=None, dimension_separator="/"), open(d + "/.zarray", "w"))
            for i in range(2):
                for j in range(2):
                    for k in range(2):
                        c = np.zeros((4, 4, 4), np.uint8)
                        p = a[i * 4:i * 4 + 4, j * 4:j * 4 + 4, k * 4:k * 4 + 4]
                        c[:p.shape[0]] = p
                        os.makedirs(f"{d}/{i}/{j}", exist_ok=True)
                        c.tofile(f"{d}/{i}/{j}/{k}")
            got = volume.Volume(d).read(1, 9, -3, 5, 2, 11, step=2)
        want = np.zeros((4, 8, 9), np.uint8)
        want[:3, 3:, :6] = a[1:6:2, 0:5, 2:8]
        np.testing.assert_array_equal(got, want)

    def test_asks_again_when_the_server_hangs_up(self):
        class Answer:
            status_code, content = 200, b"ok"

            def raise_for_status(self):
                pass

        class Session:
            calls = 0

            def get(self, *a, **k):
                self.calls += 1
                if self.calls < 3:
                    raise ConnectionError("hung up")
                return Answer()
        v = volume.Volume.__new__(volume.Volume)
        v.path, v.remote, v.cache_dir, v.session = "http://x", True, None, Session()
        self.assertEqual((v._bytes("0/0/0"), v.session.calls), (b"ok", 3))

    def test_area_of_a_slanted_sheet(self):
        i, j = np.mgrid[0:11, 0:21].astype(np.float32)
        G = np.stack([4 * j + 3 * i, 0 * i, 10 + 4 * i], -1)            # cells of 4 x 4, pushed 3 to the side
        self.assertAlmostEqual(tifxyz.area_cm2(G, 1e4), 16 * 200, places=2)

    def test_example_piece_agrees_with_the_table(self):
        rows = [ln.rstrip("\n").split("\t") for ln in open(os.path.join(HERE, "data", "areas.tsv"))]
        r = next(dict(zip(rows[0], r)) for r in rows if r[0] == "T024_z06829_a")
        G = tifxyz.read(os.path.join(HERE, "examples", "T024_z06829_a"))
        self.assertAlmostEqual(tifxyz.area_cm2(G, 9.362), float(r["cm2"]), places=2)

    @unittest.skipUnless(SHAPES, "unpack the clean and the rest zip first")
    def test_shipped_areas_agree_with_their_table(self):
        """Every row: the folder is there, and the area can be measured again from its shape (first 40 areas)."""
        rows = [ln.rstrip("\n").split("\t") for ln in open(os.path.join(HERE, "data", "areas.tsv"))]
        T = [dict(zip(rows[0], r)) for r in rows[1:]]
        for r in T:
            self.assertTrue(os.path.exists(os.path.join(HERE, "data", r["folder"], r["area"], "x.tif")), r["area"])
        for r in T[:40]:
            G = tifxyz.read(os.path.join(HERE, "data", r["folder"], r["area"]))
            self.assertAlmostEqual(tifxyz.area_cm2(G, 9.362), float(r["cm2"]), places=2)

    @unittest.skipUnless(STRIPS, "unpack a strips zip first")
    def test_packed_strips(self):
        """Every strip opens at the height its file name says, and has the area and the turn number of the big table."""
        rows = {}
        with gzip.open(os.path.join(HERE, "turn_numbers", "strips.tsv.gz"), "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rows[int(r["unit_z"]), int(r["piece"]), int(r["strand"]), r["half"]] = r
        for f in [f for k in STRIPS for f in sorted(glob.glob(k + "/z*.npz"))[3::20]]:
            z, d = int(os.path.basename(f)[1:6]), np.load(f)
            area = {}
            for i, k in enumerate(zip(d["piece"].tolist(), d["strand"].tolist(), d["half"].tolist())):
                r = rows[(z, *k)]
                self.assertEqual((int(r["turn"]), r["grade"]), (int(d["turn"][i]), str(d["grade"][i])))
                area[k] = area.get(k, 0) + float(d["cm2"][i])
            for k, a in area.items():
                self.assertAlmostEqual(a, float(rows[(z, *k)]["cm2"]), places=3)
            with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()):
                sheets.strips(Namespace(file=f, number=None, turn=None, grade=None, all=False, together=True, out=t))
                G = tifxyz.read(os.path.join(t, os.listdir(t)[0]))
            h = G[..., 2][G[..., 2] > 0]
            self.assertTrue(z <= h.min() and h.max() < z + 368, (f, h.min(), h.max()))
            self.assertAlmostEqual(tifxyz.area_cm2(G, 9.362) / d["cm2"].sum(), 1, places=2)

    @unittest.skipUnless(SHAPES, "unpack the clean and the rest zip first")
    def test_join(self):
        with tempfile.TemporaryDirectory() as d:
            with contextlib.redirect_stdout(io.StringIO()):
                sheets.join(Namespace(data=os.path.join(HERE, "data"), turn=17, out=d + "/T17", clean_only=False, voxel_um=9.362))
            G = tifxyz.read(d + "/T17")
        self.assertGreater((G[..., 2] > 0).sum(), 100000)


if __name__ == "__main__":
    unittest.main()
