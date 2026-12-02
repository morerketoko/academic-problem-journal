from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt


GRID = tuple((1, row, col) for row, col in product((-1, 0, 1), repeat=2))
SEED = (180625, 138600, 41496)


def cross(left, right):
    return tuple(left[(idx+1)%3]*right[(idx+2)%3]-left[(idx+2)%3]*right[(idx+1)%3] for idx in range(3))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def frame(points):
    cofactors = [cross(points[(idx+1)%3], points[(idx+2)%3]) for idx in range(3)]
    scales = [dot(normal, points[3]) for normal in cofactors]
    if not all(scales) or not dot(cofactors[0], points[0]):
        return None
    return tuple(tuple(scale*val for val in point) for scale, point in zip(scales, points))


def primitive(vals):
    divisor = gcd(*vals) * (1 if next(val for val in vals if val)>0 else -1)
    return tuple(val//divisor for val in vals)


@lru_cache(None)
def squareclass(val):
    for root in range(isqrt(abs(val)), 1, -1):
        if val % (root*root)==0:
            return val//(root*root)
    return val


def check(report=None):
    sources = [basis for points in combinations(GRID, 4) if (basis:=frame(points))]
    targets = [tuple(zip(*basis)) for points in permutations(GRID, 4) if (basis:=frame(points))]
    seen = set()
    grid = set(GRID)
    overlaps = Counter()
    weights = Counter()
    hits = Counter()
    for basis in sources:
        adj = tuple(zip(*(cross(basis[(idx+1)%3],basis[(idx+2)%3]) for idx in range(3))))
        for target in targets:
            matrix = primitive(tuple(dot(row,col) for row in target for col in adj))
            if matrix in seen:
                continue
            seen.add(matrix)
            rows = matrix[:3],matrix[3:6],matrix[6:]
            images = [tuple(dot(row,pt) for row in rows) for pt in GRID]
            scales = [pt[0] for pt in images if pt[0] and primitive(pt) in grid]
            overlaps[len(scales)] += 1
            weights[max(Counter(map(squareclass,scales)).values())] += 1
            if report and max(Counter(map(squareclass,scales)).values())>=7:
                report(matrix,images)
            coeff = primitive(tuple(dot(SEED,col) for col in zip(*rows)))
            cells = {dot(coeff,pt) for pt in GRID}
            if len(cells)!=9:
                continue
            for sign in (-1,1):
                if sum(val*sign>=0 and isqrt(val*sign)**2==val*sign for val in cells)>=7:
                    hits[(sign*coeff[0],*sorted(map(abs,coeff[1:]),reverse=True))] += 1
    return len(sources),len(targets),len(seen),sorted(overlaps.items()),sorted(weights.items()),dict(hits)


if __name__=='__main__':
    print(check())
