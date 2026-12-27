import ast
import ctypes as ct
import importlib
import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from cards import PARTS, card
from weather import CUES, EFFECTS, FPS, ROOT, TIMES, controls, frame, ground, lib, view

lib.sole.argtypes = [ct.c_int] + [ct.c_float] * 4
lib.sole.restype = ct.c_float


class EventTest(TestCase):
    def test_part_cards(self):
        paths = sorted(ROOT.glob("*.part.json"))
        self.assertEqual(len(paths), len(PARTS))
        for path in paths:
            info = json.loads(path.read_text())
            self.assertEqual(path.name, info["name"] + ".part.json")
            self.assertEqual(info["module"], "weather.py")
            module = importlib.import_module(Path(info["module"]).stem)
            call = ast.parse(info["call"], mode="eval").body
            kwargs = {item.arg: ast.literal_eval(item.value) for item in call.keywords}
            scene = kwargs["scene"]
            self.assertEqual(info, card(scene))
            render = getattr(module, call.func.id)
            actual = render(**kwargs)
            self.assertEqual(actual.shape, (540, 960, 3))
            self.assertGreater(float(actual.std()), 12)
            for camera in info["views"]:
                self.assertEqual(
                    view(scene)[:7], camera["eye"] + camera["look"] + [camera["lens"]]
                )
                measured, distance = render(**kwargs, measure=True)
                np.testing.assert_array_equal(actual, measured)
                self.assertGreater(distance, 2)
                print(info["name"], "centre ray (m)", distance)
            for x, y, yaw in info.get("stand", []):
                # Instantiate the same 1.70 m traveller on the card's ground.
                # Shoot down from each actual sole vertex against static geometry.
                z = ground(scene, x, y)
                error = lib.sole(scene, x, y, yaw, z)
                print(info["name"], "sole error (m)", error)
                self.assertLessEqual(error, 0.01)
            self.assertNotIn("seat", info)

    def test_day(self):
        for i, tracks in CUES.items():
            clear = {k: (0, a, b) for k, (_, a, b, _) in tracks.items()}
            np.testing.assert_array_equal(
                frame(i, 4, 144, 81, clear), frame(i, 4, 144, 81, day=True)
            )

    def test_individual_cues(self):
        for i, tracks in CUES.items():
            for name, (_, a, b, kind) in tracks.items():
                cue = {name: (0.4, 1, 9)}
                idx = EFFECTS.index(name)
                vals = [controls(i, t, cue)[idx] for t in (0, 5, 10)]
                self.assertGreater(vals[1], 0)
                self.assertLessEqual(max(vals), 0.40001)
                if kind not in ("level", "fall"):
                    self.assertEqual(vals[0], 0)
                if kind not in ("level", "rise"):
                    self.assertEqual(vals[2], 0)
                if kind != "level":
                    self.assertGreater(len(set(vals)), 1)
                interval = {name: (0.8, 2, 7, "window")}
                for t in (1, 2, 7, 9):
                    self.assertEqual(controls(i, t, interval)[idx], 0)
                self.assertGreater(controls(i, 4.5, interval)[idx], 0.7)
                t = (a + b) * 0.5
                base = frame(i, t, 240, 135)
                remove = frame(i, t, 240, 135, {name: (0, a, b)})
                self.assertTrue(np.any(base != remove), name)

    def test_daylight_horizon_and_progression(self):
        for i, k, t in [(1, "swell", 9), (2, "dark", 0), (2, "dark", 10)]:
            self.assertEqual(controls(i, t)[EFFECTS.index(k)], 0)
        self.assertEqual(controls(2, 5)[3], 1)
        b = [frame(2, t, 320, 180).mean() for t in (0, 2.5, 5, 7.5, 10)]
        self.assertTrue(b[0] > b[1] > b[2] < b[3] < b[4])
        dark = frame(2, 5, 320, 180)
        self.assertGreater(dark[81:92, 114:].mean(), 2 * dark[:30, 114:].mean())
        for i, name in [(3, "fracture"), (3, "slide"), (4, "flood")]:
            v = [controls(i, k / FPS)[EFFECTS.index(name)] for k in range(240)]
            self.assertEqual((v[0], v[-1]), (0, 1))
            self.assertTrue(np.all(np.diff(v) >= 0))

    def test_order_independent(self):
        a = frame(1, 3, 320, 180)
        frame(1, 8, 320, 180)
        np.testing.assert_array_equal(a, frame(1, 3, 320, 180))

    def test_limits(self):
        for bad in [
            {"bolt": (1, 0, 0.01)},
            {"bolt": (1.01, 1, 5)},
            {"sparkle": (1, 0, 3)},
        ]:
            with self.assertRaises(ValueError):
                controls(6, 0, bad)
        with self.assertRaises(ValueError):
            frame(1, width=0)
        self.assertTrue(all(t < 10 for pair in TIMES for t in pair))
