from itertools import combinations, permutations, product
from math import gcd, isqrt
from runpy import run_path


model = run_path('boyer-root-four.py')
grid, area = model['grid'], model['area']


def layouts():
    for points in permutations(grid, 3):
        if any(tuple((sx*y, sy*x) if swap else (sx*x, sy*y) for x,y in points) < points
               for sx,sy,swap in product((-1,1), (-1,1), (False,True))):
            continue
        first, second, third = points
        det = area(*points)
        if not det:
            continue
        weights = []
        for pos in grid:
            left, right = area(first,pos,third), area(first,second,pos)
            weights.append(tuple(det*coef for coef in (det-left-right,left,right)))
        yield weights, [idx for idx,pos in enumerate(grid) if pos not in points]


def line_extensions(roots, numer_limit, denom_limit):
    low,middle,high = roots
    assert low**2+high**2 == 2*middle**2
    hits = set()
    for start,end in permutations(grid,2):
        if any((a+b)%2 for a,b in zip(start,end)):
            continue
        if any(tuple((sx*y,sy*x) if swap else (sx*x,sy*y) for x,y in (start,end)) < (start,end)
               for sx,sy,swap in product((-1,1),(-1,1),(False,True))):
            continue
        for fourth in grid:
            det = area(start,end,fourth)
            if not det:
                continue
            coeff = []
            for pos in grid:
                left,right = area(start,pos,fourth),area(start,end,pos)
                coeff.append((det*((det-left-right)*low**2+left*high**2),det*right))
            for denom in range(1,denom_limit+1):
                terms = [fixed*denom**2 for fixed,_ in coeff]
                for numer in range(numer_limit+1):
                    if gcd(numer,denom)!=1:
                        continue
                    values = [base+weight*numer**2 for base,(_,weight) in zip(terms,coeff)]
                    if len(set(values))!=9 or sum(val>=0 and isqrt(val)**2==val for val in values)<7:
                        continue
                    common = gcd(*values)
                    assert isqrt(common)**2==common
                    center = values[4]
                    hits.add((center//common,*sorted(abs(values[idx]-center)//common for idx in (5,7))))
    return hits


def search(roots, placements):
    first, second, third = (root**2 for root in roots)
    hits = set()
    for weights, extra in placements:
        def cell(index):
            aa,bb,cc = weights[index]
            return aa*first+bb*second+cc*third
        misses = 0
        for idx in extra:
            value = cell(idx)
            if value < 0 or isqrt(value)**2 != value:
                misses += 1
                if misses > 2:
                    break
        if misses <= 2:
            values = list(map(cell,range(9)))
            if len(set(values)) != 9:
                continue
            common = gcd(*values)
            assert isqrt(common)**2 == common
            center = values[4]
            hits.add((center//common,*sorted(abs(values[idx]-center)//common for idx in (5,7))))
    return hits


if __name__ == '__main__':
    placements = list(layouts())
    assert search((205,289,373), placements) == {(180625,41496,138600)}
    assert (180625,41496,138600) in line_extensions((23,205,289),373,1)
    primes = (5,7,11,13,17,19,23,29,31,37,41,43)
    triples = set()
    for prime, other in combinations(primes,2):
        pool = sorted(prime**a * other**b for a,b in product(range(5),repeat=2))
        triples.update(roots for roots in combinations(pool,3) if gcd(*roots)==1)
    collinear, hits = [], set()
    for roots in sorted(triples):
        low, middle, high = roots
        if low*low+high*high == 2*middle*middle:
            collinear.append(roots)
        hits.update(search(roots, placements))
    print(len(triples),len(placements),collinear,sorted(hits))
    for roots in collinear:
        print(roots,sorted(line_extensions(roots,512,32)))
