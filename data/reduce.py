"""Rebuild numeric inputs from local source archives, no network calls."""
import csv
import gzip
from pathlib import Path
from argparse import ArgumentParser

HERE = Path(__file__).resolve().parent


def stars(path):
    with gzip.open(path, 'rt') as f:
        rows = sorted((r for r in csv.DictReader(f) if r['id'] != '0' and float(r['mag']) <= 6.5),
                      key=lambda r: float(r['mag']))
    cols = 'id ra dec pmra pmdec mag ci'.split()
    with (HERE/'stars.csv').open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            w.writerow([r[k] or ('0.64' if k == 'ci' else '0') for k in cols])
    print(len(rows), 'stars')


def ephemerides(sun, moon):
    def parse(p):
        lines = p.read_text().split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
        return [(r[1].strip(), r[4].strip(), r[5].strip()) for r in csv.reader(lines)]
    with (HERE/'horizons.csv').open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('jd_ut sun_az sun_alt moon_az moon_alt'.split())
        for s, m in zip(parse(sun), parse(moon), strict=True):
            assert s[0] == m[0]
            w.writerow([*s, *m[1:]])


if __name__ == '__main__':
    p = ArgumentParser()
    for key in ('catalogue', 'sun', 'moon'):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    stars(args.catalogue)
    ephemerides(args.sun, args.moon)
