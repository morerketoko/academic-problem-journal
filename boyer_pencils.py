from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt
from sys import argv

from boyer_stride import divisors


def square(value):
    return value >= 0 and isqrt(value)**2 == value


@cache
def starts(gap):
    return {((gap//factor-factor)//2)**2 for factor in divisors(gap)
            if factor**2 <= gap and (factor-gap//factor)%2 == 0}


def grid(triple):
    center, first, second = triple
    return tuple(center + hor*first + ver*second for hor,ver in product((-1,0,1),repeat=2))


def analyze(seed, direction):
    initial, slopes = grid(seed), grid(direction)
    groups = defaultdict(list)
    for value,slope in zip(initial,slopes):
        groups[slope].append(value)
    static = sum(map(square,groups.pop(0,[])))
    if static + len(groups) >= 7:
        return None
    parameters = set()
    for slope,values in groups.items():
        for low,high in combinations(sorted(values),2):
            for lower_square in starts(high-low):
                if (lower_square-low)%slope == 0:
                    parameters.add((lower_square-low)//slope)
    hits = []
    for param in parameters:
        triple = tuple(value+param*step for value,step in zip(seed,direction))
        cells = grid(triple)
        if len(set(cells)) == 9 and sum(map(square,cells)) >= 7:
            center,first,second = triple
            common = gcd(center,first,second)
            high,low = sorted((abs(first)//common,abs(second)//common),reverse=True)
            hits.append((param,(center//common,high,low)))
    assert any(param == 0 for param,_ in hits)
    return len(parameters),hits


def planes(seed):
    initial = grid(seed)
    for horiz,vert in ((1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1),(1,2),(1,-2)):
        slopes = grid((0,horiz,vert))
        groups = defaultdict(list)
        for slope,value in zip(slopes,initial):
            groups[slope].append(value)
        masks = sum(sum(sum(slopes[index]==slope for index in mask)>=2 for slope in groups)>=2
                    for mask in combinations(range(9),7))
        constraints = {}
        for slope, values in groups.items():
            constraints[slope] = {root-low for low,high in combinations(sorted(values),2)
                                  for root in starts(high-low)}
        hits = set()
        for left,right in combinations(groups,2):
            for first,second in product(constraints[left],constraints[right]):
                if (first-second)%(left-right):
                    continue
                param = (first-second)//(left-right)
                center = seed[0]+first-param*left
                big,small = seed[1]+param*horiz,seed[2]+param*vert
                cells = grid((center,big,small))
                if len(set(cells))==9 and sum(map(square,cells))>=7:
                    common = gcd(center,big,small)
                    hits.add((center//common,*sorted((abs(big)//common,abs(small)//common),reverse=True)))
        if abs(horiz)==abs(vert):
            for mask in combinations(range(9),7):
                repeated = [slope for slope in groups if sum(slopes[index]==slope for index in mask)>=2]
                if len(repeated)<2:
                    assert repeated==[0] and all(index in mask for index in range(9) if abs(slopes[index])!=1)
            extreme, = groups[2]
            for shift in constraints[0]:
                center = seed[0]+shift
                if not all(square(value+shift) for value in groups[0]):
                    continue
                for root in range(isqrt(2*center)+1):
                    if not square(2*center-root**2) or (root**2-shift-extreme)%2:
                        continue
                    param = (root**2-shift-extreme)//2
                    big,small = seed[1]+param*horiz,seed[2]+param*vert
                    cells = grid((center,big,small))
                    if len(set(cells))==9 and sum(map(square,cells))>=7:
                        common = gcd(center,big,small)
                        hits.add((center//common,*sorted((abs(big)//common,abs(small)//common),reverse=True)))
            masks = 36
        print('plane:',(horiz,vert),'covered masks:',masks,'hits:',sorted(hits))


def run(bound):
    seed = (180625,138600,41496)
    counts = [0,0,0]
    classes = set()
    for direction in product(range(-bound,bound+1),repeat=3):
        if gcd(*direction) != 1 or next(item for item in direction if item) < 0:
            continue
        result = analyze(seed,direction)
        if result is not None:
            total,hits = result
            counts[0] += 1
            counts[1] += total
            counts[2] += sum(param != 0 for param,_ in hits)
            classes.update(shape for _,shape in hits)
    print('direction bound:',bound,'certified lines:',counts[0],'line-parameter pairs:',counts[1],
          'nonzero seven-square incidences:',counts[2],'classes:',sorted(classes))
    planes(seed)


if __name__ == '__main__':
    run(int(argv[1]) if len(argv)>1 else 12)
