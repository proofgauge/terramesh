"""Six scenes in metres, +X east, +Y north, +Z up. Lens on a 36 mm wide sensor."""

from pathlib import Path
import numpy as np
from PIL import Image
import ctypes as ct
import math
import vault

NAMES = ("strait", "stars", "sprout", "steppe", "oasis", "ascent")
SECONDS = (16, 8, 10, 8, 16, 12)
STAND = (
    (-26, 13),
    (6.12, -7.21),
    (1.16, 4.18),
    (2.31, 11.22),
    (1.49, 8.83),
    (-2.29, 6.21),
)
MODES = ("cycle", "morning", "moon", "day")
P, F, I = ct.c_void_p, ct.c_float, ct.c_int
lib = ct.CDLL(str(Path(__file__).with_name("libvista.so").resolve()))
for name, params, returned in [
    ("setup", [I, F, F, I], P),
    ("release", [P], None),
    ("terrain", [P, F, F], F),
    ("sole", [P, I], F),
    ("stature", [P], F),
    ("keylight", [P, P], None),
    ("probe", [P, P], F),
    ("draw", [P, I, I, P, F, I, I, P, I, P, P], I),
]:
    func = getattr(lib, name)
    func.argtypes = params
    func.restype = returned


def camera(idx, u):
    s = u * u * (3 - 2 * u)
    if idx == 0:
        eye = [-2.4 + 5.7 * s, -48, 21]
        d = [-0.089, 1, 0.082]
        mm = 27
    if idx == 1:
        eye = [0, 0, 1.52]
        a = math.radians(154)
        e = math.radians(21)
        d = [math.sin(a) * math.cos(e), math.cos(a) * math.cos(e), math.sin(e)]
        mm = 14
    if idx == 2:
        eye = [-0.008 + 0.019 * s, -0.108, 0.029 + 0.016 * s]
        d = [-eye[0], 0.108, 0.016 + 0.016 * s - eye[2]]
        mm = 27
    if idx == 3:
        eye = [-0.16 + 0.38 * s, -0.31, 1.05 + 0.49 * s]
        d = [-0.047, 1, -0.067 + 0.037 * s]
        mm = 24
    if idx == 4:
        eye = [-0.62 + 7.68 * s**2, -1.3 + 9.77 * s**2, 1.83 + 6.47 * s**3]
        a = math.radians(-20 + 61 * s)
        d = [math.sin(a), math.cos(a), 0.157 - 0.254 * s]
        mm = 22
    if idx == 5:
        eye = [
            0.45 + 192 * s**4,
            -0.5 + 1250 * s**4,
            1.62 + 11.8 * s + 302 * s**2 + 1255 * s**5,
        ]
        d = [-0.029 + 0.241 * s, 1, 0.08 - 0.518 * s]
        mm = 23
    return [*eye, *(a + b for a, b in zip(eye, d)), mm]


class View:
    def __init__(self, name, person=False, mode="cycle"):
        self.idx = NAMES.index(name)
        self.name = name
        self.person = person
        self.mode = MODES.index(mode)
        if self.mode in (1, 2) and self.idx != 0:
            raise ValueError("Use only for the strait")
        self.seconds = SECONDS[self.idx] if self.mode not in (1, 2) else 8
        self.stand = STAND[self.idx]
        self.ptr = lib.setup(self.idx, *self.stand, int(person))
        if not self.ptr:
            raise RuntimeError("scene setup failed")

    def close(self):
        if self.ptr:
            lib.release(self.ptr)
            self.ptr = None

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def require_open(self):
        if not self.ptr:
            raise RuntimeError("view already closed")

    def support(self):
        self.require_open()
        return lib.stature(self.ptr), [lib.sole(self.ptr, i) for i in (-1, 1)]

    def sun(self):
        self.require_open()
        data = np.empty(3, np.float32)
        lib.keylight(self.ptr, data.ctypes.data)
        return data.tolist()

    def ground(self, x, y):
        self.require_open()
        return float(lib.terrain(self.ptr, x, y))

    def depth(self, cam):
        self.require_open()
        c = np.ascontiguousarray(cam, np.float32)
        if c.shape != (7,):
            raise ValueError("camera")
        return float(lib.probe(self.ptr, c.ctypes.data))

    def draw(self, u=0.5, width=960, samples=4, cam=None):
        self.require_open()
        if (
            width < 64
            or width > 4096
            or width % 32
            or samples not in (1, 4)
            or not 0 <= u <= 1
        ):
            raise ValueError("parameters")
        c = np.ascontiguousarray(
            camera(self.idx, u) if cam is None else cam, np.float32
        )
        if (
            c.shape != (7,)
            or not np.isfinite(c).all()
            or c[6] <= 0
            or np.linalg.norm(c[:2] - c[3:5]) < 1e-7
        ):
            raise ValueError("camera")
        img = np.empty((width * 9 // 16, width, 3), dtype=np.uint8)
        stars = vault.batch(u) if self.idx == 1 else None
        gal = vault.galaxy(u) if self.idx == 1 else None
        self.visible = lib.draw(
            self.ptr,
            width,
            img.shape[0],
            c.ctypes.data,
            u,
            self.mode,
            samples,
            None if stars is None else stars.ctypes.data,
            len(stars) if stars is not None else 0,
            None if gal is None else gal.ctypes.data,
            img.ctypes.data,
        )
        return img
