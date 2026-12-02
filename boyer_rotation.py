from fractions import Fraction as Frac
from itertools import combinations
from math import isqrt


def root(value):
    if value < 0:
        return None
    num, den = isqrt(value.numerator), isqrt(value.denominator)
    return Frac(num, den) if (num*num, den*den) == (value.numerator, value.denominator) else None


def det(left, right):
    return left[0]*right[1] - left[1]*right[0]


def admissible(cosine):
    return abs(cosine) < 1 and all(root((1+sign*cosine)/2) is not None for sign in (-1, 1))


def audit():
    slots = ((1, 0), (0, 1), (1, 1), (1, -1))
    repeats, collisions, admissible_bad = set(), set(), set()
    for left, right in combinations(slots, 2):
        rows = []
        for slot in slots:
            if slot in (left, right):
                continue
            first = Frac(det(slot, right), det(left, right))
            second = Frac(det(left, slot), det(left, right))
            repeats.add((1-first**2-second**2)/(2*first*second))
            rows.extend([(first, second), (-first, -second)])
        for one, two in combinations(rows, 2):
            cross = det(one, two)
            if not cross:
                continue
            horiz, vert = (one[1]-two[1])/cross, (two[0]-one[0])/cross
            delta = root((1-horiz**2)*(1-vert**2))
            if delta is not None:
                collisions.update((horiz*vert-delta, horiz*vert+delta))
    admissible_bad.update(filter(admissible, repeats | collisions))
    print('repeated-root cosines:', sorted(repeats))
    print('shared-root rational cosines:', sorted(collisions))
    print('admissible exceptions:', sorted(admissible_bad))
    assert not admissible_bad


if __name__ == '__main__':
    audit()
