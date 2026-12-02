from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt
import re
from urllib.request import urlopen


def published_points():
    url = 'https://verso.mat.uam.es/~enrique.gonzalez.jimenez/research/tables/rudin/5tuples_output.m'
    with urlopen(url, timeout=45) as response:
        raw = response.read()
    rows = {}
    pattern = rb'<(\d+),\s*\{([\d,\s]+)\},\s*true,\s*<((?:\s*\[[\d,\s]+\]\s*,?)+)>>'
    for code, indices, vectors in re.findall(pattern, raw):
        indices = tuple(map(int, indices.split(b',')))
        assert len(indices) == 5 and indices[0] == 0 and sum(1 << k for k in indices) == int(code)
        ratios = []
        for encoded in re.findall(rb'\[([^\]]+)\]', vectors):
            entries = list(map(int, encoded.split(b',')))
            assert len(entries) == 5 and all(isqrt(v)**2 == v for v in entries)
            slope = Fraction(entries[-1]-entries[0], indices[-1])
            assert entries == [entries[0]+slope*i for i in indices]
            if slope:
                ratios.append(entries[0]/slope)
        assert indices not in rows
        rows[indices] = tuple(ratios)
    assert rows[(0,1,2,5,7)] == (Fraction(1,24),)
    print('solved rows', len(rows), sha256(raw).hexdigest())
    return rows


def finite_centers(mask, rows):
    for group in combinations(mask, 5):
        step = gcd(*(k-group[0] for k in group))
        direct = tuple((k-group[0])//step for k in group)
        for reverse in (False, True):
            indices = tuple(direct[-1]-i for i in reversed(direct)) if reverse else direct
            if indices not in rows:
                continue
            origin, stride = (group[-1], -step) if reverse else (group[0], step)
            centers = []
            for ratio in rows[indices]:
                center = stride*ratio-origin
                values = [(center+k)*center.denominator for k in mask]
                if center>0 and min(values)>=0 and all(isqrt(int(a*b))**2==a*b for a,b in combinations(values,2)):
                    centers.append(center)
            return centers
    return None
