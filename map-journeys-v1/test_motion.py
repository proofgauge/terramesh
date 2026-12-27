import ast
import json
import unittest
from pathlib import Path

import cv2
from check import cinematics
from maps import N
from parts import cards, motion
from render import check


class Test(unittest.TestCase):
    def test_motion(self):
        cinematics()

    def test_cards(self):
        self.assertEqual(len(list(Path("cards").glob("*.part.json"))), 9)
        for data in cards():
            js = json.loads(Path("cards", data["name"] + ".part.json").read_text("utf8"))
            self.assertEqual(js, data)
            self.assertFalse({"stand", "seat", "views", "ground", "size_m"} & js.keys())
            tree = ast.parse(js["call"], mode="eval").body
            self.assertEqual(tree.func.id, "motion")
            obj = motion(*(ast.literal_eval(v) for v in tree.args))
            before = None
            for i in [0, 96, 191] if js["name"] == "gate" else range(N):
                frame, state = obj.frame(i / (N - 1))
                self.assertEqual(frame.shape, (810, 1440, 3))
                check(state, i)
                if state.get("secondary") is not None:
                    check({**state, "xy": state["secondary"]}, i)
                if i == 0:
                    before = frame.copy()
            self.assertGreater(cv2.absdiff(before, frame).mean(), 0.15)
            del obj

    def test_overlap(self):
        with self.assertRaises(AssertionError):
            check({"rect": [(0, 0, 26, 25), (25, 1, 39, 60)], "boxes": []}, 0)


if __name__ == "__main__":
    unittest.main()
