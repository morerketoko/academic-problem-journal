from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt


def canonical(row):
    divisor = gcd(*row)
    if not divisor:
        return None
    if next(value for value in row if value) < 0:
        divisor = -divisor
    return tuple(value // divisor for value in row)


def cross(left, right):
    return canonical(tuple(left[(idx+1)%3]*right[(idx+2)%3]-left[(idx+2)%3]*right[(idx+1)%3] for idx in range(3)))


def census():
    grid = [(1, first, second) for first, second in product((-1, 0, 1), repeat=2)]
    counts = Counter()
    survivors = []
    for selected in combinations(grid, 7):
        secants = {cross(*pair) for pair in combinations(selected, 2)}
        for plane in {cross(*pair) for pair in combinations(secants, 2)}:
            pivot = next(idx for idx in range(3) if plane[idx])
            def restrict(row):
                return tuple(plane[pivot]*row[idx]-plane[idx]*row[pivot] for idx in range(3) if idx != pivot)
            all_rows = list(map(restrict, grid))
            if (0, 0) in all_rows or len(set(all_rows)) != 9:
                continue
            groups = {}
            for cell in selected:
                row = restrict(cell)
                groups.setdefault(canonical(row), []).append(next(value for value in row if value))
            size = len(groups)
            if size > 4:
                continue
            counts[size] += 1
            if all(all(ref*val > 0 and isqrt(ref*val)**2 == ref*val for val in values) for values in groups.values() for ref in values[:1]):
                survivors.append((plane, size, selected))
    return sorted(counts.items()), survivors


if __name__ == '__main__':
    print(census())
