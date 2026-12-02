from itertools import combinations, product
from math import gcd, prod

from boyer_gaussian import mul, splits, square
from boyer_search import parameters


def audit():
    residues = {root**2 % 24 for root in range(24)}
    surviving = []
    for center, left, right in product(range(24), repeat=3):
        cells = [(center + hor * left + ver * right) % 24
                 for hor, ver in product((-1, 0, 1), repeat=2)]
        if sum(cell in residues for cell in cells) < 7:
            continue
        if all(cell % 3 == 0 for cell in cells) or all(cell % 4 == 0 for cell in cells):
            continue
        surviving.append((center, left, right))
    assert surviving == [(1, 0, 0)]


def run():
    factors = [(2, 1), (3, 2), (4, 1), (5, 2), (6, 1), (5, 4), (7, 2), (6, 5)]
    seen = set()
    hits = set()
    for group in combinations(factors, 3):
        for powers in product(range(5), repeat=3):
            center = prod((real**2 + imag**2)**power
                          for (real, imag), power in zip(group, powers))
            if center % 24 != 1 or center in seen:
                continue
            seen.add(center)
            choices = [splits(*factor, power) for factor, power in zip(group, powers)]
            full = set()
            for first, second, third in product(*choices):
                root, _ = mul((1, 1), mul(first, mul(second, third)))
                diff = abs(center - root**2)
                if diff and diff % 24 == 0:
                    full.add(diff)
            for first, second in combinations(full, 2):
                for left, right in parameters(first, second):
                    large, small = sorted((left, right), reverse=True)
                    if large % 24 or small % 24 or not small or large in (small, 2*small):
                        continue
                    if gcd(center, gcd(large, small)) != 1:
                        continue
                    diffs = (large, small, large + small, large - small)
                    missing = [diff for diff in diffs if diff not in full]
                    base = 8 - 2 * len(missing) + square(center)
                    if base + len(missing) >= 7 and base + sum(
                        square(center + diff) or square(center - diff) for diff in missing
                    ) >= 7:
                        hits.add((center, large, small))
    print('eligible centers:', len(seen), 'gcd-one hits:', sorted(hits))
    assert (180625, 138600, 41496) in hits


if __name__ == '__main__':
    audit()
    run()
