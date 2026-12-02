from collections import defaultdict
from itertools import combinations, product
from math import gcd, isqrt
from sys import argv

from boyer_search import parameters


def rotate(real, imag):
    norm = real*real+imag*imag
    length = isqrt(norm)
    if length*length != norm:
        return None
    assert length
    if not imag:
        return 1,0
    divisor = gcd(length+real,imag)
    return (length+real)//divisor,-imag//divisor


def scan(bound):
    groups = defaultdict(list)
    for real in range(1,isqrt(bound)+1):
        for imag in range((real+1)%2,isqrt(bound-real*real)+1,2):
            groups[real*real+imag*imag].append((real*real-imag*imag,2*real*imag))
    relations = rotations = 0
    shapes, hits = set(), set()
    for norm, reps in groups.items():
        for triple in combinations(reps,3):
            for weights in ((1,1,1),(2,1,1),(1,2,1),(1,1,2)):
                for sign1,sign2 in product((-1,1),repeat=2):
                    coeff = weights[0],sign1*weights[1],sign2*weights[2]
                    real,imag = (sum(weight*item[axis] for weight,item in zip(coeff,triple)) for axis in (0,1))
                    relations += 1
                    direction = rotate(real,imag)
                    if direction is None:
                        continue
                    horizontal,vertical = direction
                    cosine,sine = horizontal**2-vertical**2,2*horizontal*vertical
                    signed = [cosine*cross+sine*along for along,cross in triple]
                    assert sum(weight*offset for weight,offset in zip(coeff,signed))==0
                    offsets = {abs(offset) for offset in signed}
                    if 0 in offsets or len(offsets)!=3:
                        continue
                    rotations += 1
                    center = norm*(horizontal**2+vertical**2)
                    for left,right in combinations(offsets,2):
                        for first,second in parameters(left,right):
                            big,small = sorted((first,second),reverse=True)
                            if not small or big in (small,2*small) or not offsets <= {big,small,big-small,big+small}:
                                continue
                            divisor = gcd(center,gcd(big,small))
                            shape = center//divisor,big//divisor,small//divisor
                            cells = [center+i*big+j*small for i,j in product((-1,0,1),repeat=2)]
                            count = sum(value>=0 and isqrt(value)**2==value for value in cells)
                            assert count>=6 and len(set(cells))==9
                            shapes.add(shape)
                            if count>=7:
                                hits.add(shape)
    print('bound, relations, nondegenerate rotations, shapes, seven-square shapes:',bound,relations,rotations,len(shapes),sorted(hits))
    print('smallest six-or-more shape:',min(shapes,default=None),'largest center:',max((shape[0] for shape in shapes),default=None))


if __name__=='__main__':
    scan(int(argv[1]) if len(argv)>1 else 10000)
