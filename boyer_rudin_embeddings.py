from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from boyer_rudin_points import published_points


def templates():
    grid = list(product((-1, 0, 1), repeat=2))
    for chamber in (1, 2):
        ordered = sorted(grid, key=lambda pair: 3*pair[0]+chamber*pair[1])
        for group in combinations(ordered, 5):
            p, q = group[0]
            delta = [(i-p, j-q) for i,j in group]
            h = next(k for k in range(2,5) if delta[1][0]*delta[k][1] != delta[1][1]*delta[k][0])
            det = delta[1][0]*delta[h][1]-delta[1][1]*delta[h][0]
            yield chamber, group, delta, h, det


def lift(indices, ratios, patterns):
    grid = list(product((-1,0,1), repeat=2))
    for reverse in (False, True):
        steps = tuple(indices[-1]-v for v in reversed(indices)) if reverse else indices
        for chamber, group, delta, h, det in patterns:
            a = steps[1]*delta[h][1]-steps[h]*delta[1][1]
            b = delta[1][0]*steps[h]-delta[h][0]*steps[1]
            if det < 0:
                a,b,det = -a,-b,-det
            if not a>b>0 or (a-2*b)*(3-2*chamber)<=0:
                continue
            if any(a*i+b*j != det*s for (i,j),s in zip(delta,steps)):
                continue
            origin = a*group[0][0]+b*group[0][1]
            for ratio in ratios:
                intercept = (-ratio-indices[-1] if reverse else ratio)*det-origin
                seed = max(intercept+a*i+b*j for i,j in group)
                if seed<=0:
                    continue
                def square(i,j):
                    value = Fraction(intercept+a*i+b*j,seed)
                    return value>=0 and isqrt(value.numerator)**2==value.numerator and isqrt(value.denominator)**2==value.denominator
                if not all(square(i,j) for i,j in group):
                    continue
                yield (Fraction(a,b),intercept/b), sum(square(i,j) for i,j in grid)


if __name__ == '__main__':
    patterns = list(templates())
    rows = published_points()
    shapes = {}
    count = 0
    for indices, ratios in rows.items():
        if ratios:
            count += 1
            for key, squares in lift(indices,ratios,patterns):
                shapes[key] = squares
    from collections import Counter
    print('nonconstant rows, unique shapes, counts', count,len(shapes), sorted(Counter(shapes.values()).items()))
    print('seven or more', [key for key,value in shapes.items() if value>=7])
    known = [-1072,-825,-578,-247,0]
    steps = tuple(k-known[0] for k in known)
    assert ((Fraction(825,247),Fraction(180625,168*247)),7) in lift(steps,[Fraction(180625,168)+known[0]],patterns)
