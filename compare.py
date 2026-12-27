"""Offline comparison with archived JPL Horizons observer samples."""
import csv
from pathlib import Path
from orbit import at, midnight, DATA


def check(dest):
    results = []
    with (DATA/'horizons.csv').open() as f:
        for i, reference in enumerate(csv.DictReader(f)):
            jd = midnight('0030-04-07')+(i/2-35.2/15)/24
            assert abs(jd-float(reference['jd_ut'])) < 1e-8
            pos = at(jd, 31.8, 35.2)
            row = dict(mean_hour=i/2, jd_ut=reference['jd_ut'])
            for body in ('sun', 'moon'):
                for key in ('alt', 'az'):
                    name = body+'_'+key
                    value = pos[body][key+'_deg']
                    expected = float(reference[name])
                    row[name] = round(value, 7)
                    row[name+'_DE441'] = expected
                    row[name+'_error_deg'] = round(abs((expected-value+180)%360-180), 7)
            results.append(row)
    assert len(results)==48
    maximum = {k: max(r[k] for r in results) for k in results[0] if k.endswith('_error_deg')}
    if max(maximum.values()) > .2:
        raise ValueError(maximum)
    with Path(dest).open('w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(results[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    return maximum


if __name__ == '__main__':
    print(check('qa/angles.csv'))
