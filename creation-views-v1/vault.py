"""Airless east, north, up. Input epoch J1991.25, angles in degrees, motions in mas/yr."""

from pathlib import Path
import io, hashlib, csv
from zipfile import ZipFile
from functools import cache
import numpy as np
import erfa
import astronomy

TABLE = Path(__file__).with_name("hip.csv")
DIGEST = "5b105808a2ab1ddaa0e2f1397030f60d77f12af26fa4fc95451091fc55a70b35"
LAT, LON = 31.78, 35.23
# Julian 0030-04-23 at 21h UT1. For a year divisible by four there is a leap day.
JD = 365 * (30 + 4716) + (30 + 4716) // 4 + int(30.6001 * 5) + 23 - 1524.5 + 21 / 24
SPAN = 180


def reduce(archive, out):
    with ZipFile(archive) as z:
        payload = z.read("hipparcos-voidmain.csv")
    if hashlib.sha256(payload).hexdigest() != DIGEST:
        raise ValueError("Check source edition")
    keys = "HIP RAdeg DEdeg pmRA pmDE Vmag B-V".split()
    with Path(out).open("x", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(keys)
        for r in csv.DictReader(io.StringIO(payload.decode("latin-1"))):
            if all(r[k] for k in keys[:-1]) and float(r["Vmag"]) <= 6.6:
                w.writerow([r[k] for k in keys])


@cache
def catalog():
    raw = np.genfromtxt(TABLE, delimiter=",", skip_header=1)
    raw[np.isnan(raw[:, 6]), 6] = 0.62
    if not np.isfinite(raw).all():
        raise ValueError("invalid coordinates")
    return raw


def epoch(u):
    if not 0 <= u <= 1:
        raise ValueError("use 0 <= u <= 1")
    return JD + u * SPAN / 86400


def basis(jd):
    # TT-UT from the historical polynomial valid between years -500 and 500.
    q = 30.31 / 100
    dt = np.polynomial.polynomial.polyval(
        q,
        [10583.6, -1014.41, 33.78311, -5.952053, -0.1798452, 0.022174192, 0.0090316521],
    )
    tt = jd + dt / 86400
    q = erfa.pnm06a(2451545.0, tt - 2451545.0)
    s = erfa.gst06a(2451545.0, jd - 2451545.0, 2451545.0, tt - 2451545.0) + np.deg2rad(
        LON
    )
    a = np.deg2rad(LAT)
    return (
        np.array(
            [
                [-np.sin(s), np.cos(s), 0],
                [-np.cos(s) * np.sin(a), -np.sin(s) * np.sin(a), np.cos(a)],
                [np.cos(s) * np.cos(a), np.sin(s) * np.cos(a), np.sin(a)],
            ]
        )
        @ q
    )


@cache
def initial():
    raw = catalog()
    a, d = np.radians(raw[:, 1:3].T)
    x = np.cos(a)
    y = np.sin(a)
    c = np.cos(d)
    s = np.sin(d)
    # pmRA already includes cos(delta).
    rate = np.deg2rad(raw[:, 3:5].T / 3600000.0)
    p = np.array([c * x, c * y, s]).T
    v = (np.array([-y, x, x * 0]) * rate[0] + np.array([-s * x, -s * y, c]) * rate[1]).T
    return p, v


def stars(u):
    jd = epoch(u)
    p, v = initial()
    b = p + v * ((jd - 2451545.0) / 365.25 + 8.75)
    b /= np.linalg.norm(b, axis=1)[:, None]
    return b @ basis(jd).T


def batch(u):
    sky = stars(u)
    data = np.column_stack((sky, catalog()[:, 5:7]))
    return np.ascontiguousarray(data, dtype=np.float32)


def galaxy(u):
    rot = np.array(
        [
            [-0.0548755604, -0.8734370902, -0.4838350155],
            [0.4941094279, -0.4448296300, 0.7469822445],
            [-0.8676661490, -0.1980763734, 0.4559837762],
        ]
    )
    return np.ascontiguousarray(rot @ basis(epoch(u)).T, dtype=np.float32)


def independent(u):
    # Independent scalar angles and a different precession/nutation implementation.
    tab = catalog()
    jd = epoch(u)
    a, d = np.deg2rad(tab[:, 1:3].T)
    east, north = np.radians(tab[:, 3:5].T * ((jd - 2448349.0625) / 365.25) / 3600000)
    x = np.cos(d) - north * np.sin(d)
    az = a + np.arctan2(east, x)
    dec = np.arctan2(np.sin(d) + north * np.cos(d), np.hypot(x, east))
    dirs = np.array([np.cos(dec) * np.cos(az), np.cos(dec) * np.sin(az), np.sin(dec)]).T
    tm = astronomy.Time(jd - 2451545.0)
    hor = astronomy.Rotation_EQJ_HOR(tm, astronomy.Observer(LAT, LON, 0))
    n, w, z = (dirs @ hor.rot).T
    return np.array([-w, n, z]).T


def check():
    assert abs(JD - astronomy.Time.Make(30, 4, 21, 21, 0, 0).ut - 2451545.0) < 1e-7
    assert len(np.unique(catalog()[:, 0])) == len(catalog()) > 8000
    for u in np.linspace(0, 1, 9):
        a = batch(u)[:, :3]
        b = independent(u)
        error = np.degrees(
            np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), (a * b).sum(1))
        )
        assert error.max() <= 0.2
        yield (
            round(u * SPAN, 3),
            len(error),
            int((a[:, 2] > 0).sum()),
            round(float(error.max()), 7),
            int(catalog()[error.argmax(), 0]),
        )


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        reduce(*sys.argv[1:])
    else:
        for row in check():
            print(*row)
