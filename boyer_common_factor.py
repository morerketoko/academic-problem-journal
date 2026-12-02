import math
import sys
from collections import defaultdict
from itertools import combinations, product

from boyer_search import parameters


def directions(bound):
    norms = defaultdict(list)
    for real in range(1, math.isqrt(bound) + 1):
        for imag in range(1 - real % 2, math.isqrt(bound - real**2) + 1, 2):
            norm = real**2 + imag**2
            if norm % 3:
                norms[norm].append((real**2 - imag**2, 2*real*imag))
    return norms


WEIGHTS = [(first, left*second, right*third)
           for first, second, third in [(1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2)]
           for left, right in product((1, -1), repeat=2)]


def scan(bound, square_center=False, norm_rows=None):
    counts = [0, 0, 0, 0]
    largest = 0
    hits = set()
    controls = set()
    for norm, rows in (directions(bound).items() if norm_rows is None else norm_rows):
        for triple in combinations(rows, 3):
            (ax, ay), (bx, by), (cx, cy) = triple
            counts[0] += 1
            for left, middle, right in WEIGHTS:
                real = left*ax + middle*bx + right*cx
                imag = left*ay + middle*by + right*cy
                radius2 = real*real + imag*imag
                if not radius2:
                    raise ArithmeticError('vanishing relation vector')
                radius = math.isqrt(radius2)
                if radius*radius != radius2:
                    continue
                counts[1] += 1
                uu, vv = (radius + real, -imag) if imag else (1, 0)
                divisor = math.gcd(uu, vv)
                uu, vv = uu//divisor, vv//divisor
                multiplier = uu*uu + vv*vv
                center = norm*multiplier
                if center % 24 != 1 or (math.isqrt(center)**2 == center) != square_center:
                    continue
                cos, sin = uu*uu - vv*vv, 2*uu*vv
                assert (real*sin + imag*cos == 0 and multiplier <= 4*norm)
                diffs = [abs(cos*imagpart + sin*realpart) for realpart, imagpart in triple]
                if 0 in diffs or len(set(diffs)) < 3:
                    continue
                counts[2] += 1
                for major, minor in parameters(diffs[0], diffs[1]):
                    slots = {major, minor, major+minor, abs(major-minor)}
                    if len(slots) != 4 or 0 in slots or diffs[2] not in slots or math.gcd(center, math.gcd(major, minor)) != 1:
                        continue
                    rest, = slots.difference(diffs)
                    counts[3] += 1
                    largest = max(largest, center)
                    if center == 1105:
                        controls.add((center, max(major, minor), min(major, minor)))
                    if square_center or any(value >= 0 and math.isqrt(value)**2 == value for value in (center+rest, center-rest)):
                        hits.add((center, max(major, minor), min(major, minor)))
    return counts, largest, sorted(controls), sorted(hits)


if __name__ == '__main__':
    print(scan(int(sys.argv[1]), '--square-center' in sys.argv[2:]), flush=True)
