from collections import defaultdict
from itertools import combinations
from math import isqrt
from sys import argv


def parameters(first, second):
    yield first, second
    if (first + second) % 2 == 0:
        yield (first + second) // 2, abs(first - second) // 2
    for corner, edge in ((first, second), (second, first)):
        yield corner, abs(corner - edge)
        yield corner, corner + edge


def search(limit):
    squares = {root**2 for root in range(isqrt(2 * limit) + 1)}
    pairs = defaultdict(list)
    for lower in range(isqrt(limit) + 1):
        for upper in range(lower + 2, isqrt(2 * limit - lower**2) + 1, 2):
            center = (lower**2 + upper**2) // 2
            pairs[center].append(center - lower**2)
    hits = set()
    for center, offsets in pairs.items():
        for first, second in combinations(offsets, 2):
            for left, right in parameters(first, second):
                large, small = sorted((left, right), reverse=True)
                diffs = (large, small, large + small, large - small)
                if min(diffs) == 0 or len(set(diffs)) != 4:
                    continue
                cells = {center + sign * diff for diff in diffs for sign in (-1, 1)} | {center}
                if min(cells) >= 0 and len(cells & squares) >= 7:
                    hits.add((center, large, small))
    return hits


def direct(limit):
    hits = set()
    for center in range(1, limit + 1):
        for large in range(2, center):
            for small in range(1, min(large - 1, center - large) + 1):
                grid = (center+large, center-large-small, center+small,
                        center-large+small, center, center+large-small,
                        center-small, center+large+small, center-large)
                if len(set(grid)) == 9 and sum(isqrt(cell)**2 == cell for cell in grid) >= 7:
                    hits.add((center, large, small))
    return hits


if __name__ == '__main__':
    bound = int(argv[1]) if len(argv) > 1 else 800000
    assert search(100) == direct(100)
    results = search(bound)
    expected = {(425**2 * scale**2, 138600 * scale**2, 41496 * scale**2)
                for scale in range(1, isqrt(bound) // 425 + 1)}
    print('hits:', sorted(results), 'unexpected:', sorted(results - expected))
    assert expected <= results
