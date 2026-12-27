"""Part discovery, trajectory, animation and coordinate regression checks."""

import ast
import importlib
import json
import unittest

import numpy as np

from card import PATH, card
from crossing import field, image, survey


class TestCrossing(unittest.TestCase):
    def test_card(self):
        data = json.loads(PATH.read_text())
        self.assertEqual(data["kind"], "act")
        self.assertFalse(data.get("stand") or data.get("seat"))
        self.assertEqual(data["name"], card()["name"])
        module = importlib.import_module(data["module"].removesuffix(".py"))
        expr = ast.parse(data["call"], mode="eval").body
        self.assertEqual(expr.func.id, "image")
        args = {x.arg: ast.literal_eval(x.value) for x in expr.keywords}
        saved = getattr(module, expr.func.id)(**args)
        self.assertEqual(saved.shape, (540, 960, 3))
        self.assertEqual(saved.dtype, np.uint8)
        self.assertGreater(saved.std(), 16)
        np.testing.assert_allclose(data["light"]["sun"], survey(**args)["sun"], atol=1e-5)
        self.assertEqual(len(data["views"]), 4)
        for shot, v in enumerate(data["views"], 1):
            report = module.survey(**dict(args, shot=shot))
            for key in ("eye", "look", "lens"):
                np.testing.assert_allclose(report[key], v[key], atol=1e-5)
            self.assertGreater(report["above_land_m"], 0.2)
            self.assertGreater(report["above_water_m"], 0.2)
            self.assertGreater(report["first_hit_m"], 10.0)

    def test_seam(self):
        x, y = np.meshgrid(np.linspace(-90, 90, 61), np.linspace(-80, 232, 83))
        for t in (0, 8, 13, 18, 21.25, 27, 31, 32):
            a = field(x, y, t)
            edge = (abs(x) >= 62) | (y < -59) | (y >= 196)
            self.assertTrue((a["weight"][edge] == 0).all())
            for k in ("z", "u", "v", "foam"):
                self.assertTrue(np.isfinite(a[k]).all())
                np.testing.assert_array_equal(a[k][edge], a["sea_" + k][edge])
            self.assertTrue((a["foam"] >= 0).all() and (a["foam"] <= 1).all())
        self.assertTrue(np.isnan(field(-32, 50)["ground"]))
        self.assertTrue(np.isfinite(field(0, 0)["ground"]))

    def test_shoal(self):
        for t, dry in [(0, False), (6, False), (16, True), (20, True), (23.95, True), (32, False)]:
            f = field(np.linspace(-2, 2, 13)[:, None], np.arange(96), second=t)
            self.assertTrue(((f["z"] < f["ground"]) == dry).all())
        self.assertLess(np.mean(field(0, np.arange(32), 7)["v"]), -1)

    def test_profiles(self):
        x, y = np.linspace(-25, 25, 1001), np.linspace(0, 62, 32)
        for h, w in [(10.5, 17), (4, 17), (18, 17), (10.5, 9), (10.5, 34), (18, 9), (4, 34)]:
            d = field(x[None, :], y[:, None], height_m=h, width_m=w)
            z = d["z"]
            wet = z > d["ground"]
            width = 0.05 * (np.argmax(wet[:, 500:], axis=1) + np.argmax(wet[:, 500::-1], axis=1))
            self.assertLess(abs(float(np.median(width)) - w), 1)
            for side in (z[:, :500], z[:, 500:]):
                self.assertLess(abs(float(np.median(side.max(1))) - h), h * 0.15)

    def test_order_and_scale(self):
        report = {}
        f = image(pixels=320, samples=2, threads=1, report=report)
        self.assertGreater(report["people"], 40)
        self.assertLess(report["stance_error_m"], 0.01)
        for shot in (1, 2, 4):
            image(shot, seed=41, report=report, pixels=160)
            self.assertEqual(report["people"], 0)
        np.testing.assert_array_equal(f, image(pixels=320, samples=2, threads=4))
        for opts in ({"second": 4.5}, {"height_m": 7}, {"width_m": 27}, {"seed": 781}):
            other = image(pixels=320, samples=2, **opts)
            self.assertGreater((np.abs(f.astype(float) - other)).mean(), 2)

    def test_invalid(self):
        for opts in (
            {"shot": 0},
            {"second": 9},
            {"second": float("nan")},
            {"width_m": 0},
            {"height_m": 19},
            {"samples": 0},
            {"seed": -1},
            {"threads": 0},
            {"pixels": 97},
        ):
            self.assertRaises(ValueError, image, **opts)
        self.assertRaises(ValueError, field, np.inf, -90)
        self.assertRaises(ValueError, field, 0, 0, second=40)


if __name__ == "__main__":
    unittest.main()
