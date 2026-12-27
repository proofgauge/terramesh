import hashlib
import csv
from pathlib import Path
import unittest
import numpy as np
import screen
import vault
import cards
from views import View, NAMES, camera


class Check(unittest.TestCase):
    def test_tables(self):
        self.assertEqual(
            hashlib.sha256(vault.TABLE.read_bytes()).hexdigest(),
            "385e5c4781166468e5344b4cffa6368b2a86c9eb8a7249db000aedbeb9e7bcef",
        )
        with vault.TABLE.open() as f:
            r = csv.reader(f)
            self.assertEqual(next(r), "HIP RAdeg DEdeg pmRA pmDE Vmag B-V".split())
            for k, ra, dec, a, d, v, b in r:
                self.assertTrue(
                    0 < float(ra) < 360 and abs(float(dec)) <= 90 and float(v) <= 6.6
                )
        self.assertEqual(len(list(vault.check())), 9)

    def test_reader(self):
        with self.assertRaises(ValueError):
            cards.load({"call": "other()", "module": "views.py"}, False)
        with self.assertRaises(ValueError):
            cards.load({"call": 'View("ascent")', "module": "other.py"}, True)

    def test_support(self):
        for name in NAMES:
            with self.subTest(name=name):
                self.assertEqual(len(list(cards.test_card(name))), 1)

    def test_no_flashes(self):
        screen.negative()

    def test_each_frame(self):
        for i, name in enumerate(NAMES):
            with self.subTest(name=name), View(name) as v:
                for t in np.linspace(0, 1, v.seconds * 24):
                    c = camera(i, t)
                    self.assertGreater(c[2], v.ground(*c[:2]))
                    self.assertTrue(np.isfinite(c).all())
                for u in [0.13, 0.49, 0.84]:
                    image = v.draw(u, 128, 1)
                    self.assertEqual(image.shape, (72, 128, 3))
                if name == "sprout":
                    for t in np.linspace(0.46, 0.96, 51):
                        image = v.draw(t, 320, 1).astype(int)
                        green = (image[:, :, 1] - image[:, :, 0] > 21) & (
                            image[:, :, 1] > 110
                        )
                        self.assertGreater(np.nonzero(green)[0].min(), 3)
                self.assertTrue(
                    np.array_equal(image, v.draw(0.84, 128, 1))
                    if name != "sprout"
                    else green.any()
                )

    def test_identical(self):
        with View("sprout") as v:
            frame = v.draw(0.74, 192, 1)
            v.draw(0.24, 192, 1)
            np.testing.assert_array_equal(frame, v.draw(0.74, 192, 1))
        with self.assertRaises(RuntimeError):
            v.draw()

    def test_modes(self):
        scenes = []
        for mode in ("moon", "morning"):
            with View("strait", mode=mode) as v:
                self.assertEqual(v.seconds, 8)
                scenes.append(v.draw(0.5, 192, 1))
        self.assertGreater(scenes[1].mean(), scenes[0].mean() + 15)
        with self.assertRaises(ValueError):
            View("stars", mode="moon")

    def test_reject(self):
        with View("stars") as v:
            for options in (
                {"samples": 0},
                {"width": 14},
                {"cam": [1.0, 0.0, 1.0, 1.0, 0.0, 4.0, 56.0]},
                {"u": 1.1},
            ):
                with self.assertRaises(ValueError):
                    v.draw(**options)


if __name__ == "__main__":
    unittest.main()
