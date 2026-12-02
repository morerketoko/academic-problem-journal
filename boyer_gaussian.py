from itertools import combinations, product
from math import isqrt

from boyer_search import parameters


def mul(left, right):
    real, imag = left
    other, cross = right
    return real * other - imag * cross, real * cross + imag * other


def splits(real, imag, exponent):
    powers = [(1, 0)]
    for _ in range(exponent):
        powers.append(mul(powers[-1], (real, imag)))
    return [mul(powers[index], (powers[exponent-index][0], -powers[exponent-index][1]))
            for index in range(exponent + 1)]


def offsets(fives, seventeens):
    center = 5**fives * 17**seventeens
    values = set()
    for left, right in product(splits(2, 1, fives), splits(4, 1, seventeens)):
        real, imag = mul((1, 1), mul(left, right))
        assert real**2 + imag**2 == 2 * center
        values.add(abs(center - real**2))
    return values - {0}


def square(value):
    return value >= 0 and isqrt(value)**2 == value


def examine(center, full):
    hits = set()
    for first, second in combinations(sorted(full), 2):
        for left, right in parameters(first, second):
            large, small = sorted((left, right), reverse=True)
            diffs = (large, small, large + small, large - small)
            if not small or len(set(diffs)) != 4 or large == small:
                continue
            singles = [diff for diff in diffs if diff not in full]
            base = 2 * (4 - len(singles)) + int(square(center))
            if base + len(singles) < 7:
                continue
            if base + sum(square(center+diff) or square(center-diff) for diff in singles) >= 7:
                hits.add((center, large, small))
    return hits


def main():
    found = set()
    total = 0
    for fives in range(17):
        for seventeens in range(17):
            center = 5**fives * 17**seventeens
            full = offsets(fives, seventeens)
            if center < 200000:
                brute = {center-root**2 for root in range(isqrt(center)+1)
                         if root**2 < center and square(2*center-root**2)}
                assert full == brute
            found.update(examine(center, full))
            total += 1
    expected = {(180625*factor**2, 138600*factor**2, 41496*factor**2)
                for first in range(7) for second in range(8)
                for factor in [5**first * 17**second]}
    print('centers:', total, 'hits:', len(found), 'additional:', sorted(found-expected))
    assert expected <= found


if __name__ == '__main__':
    main()
