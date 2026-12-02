from itertools import combinations, product
from math import gcd, prod

from boyer_common_factor import directions
from math import isqrt


def gaussian_gcd(left, right):
    while right!=(0,0):
        real, imag = left
        first, second = right
        norm = first**2+second**2
        quot = (2*(real*first+imag*second)+norm)//(2*norm)
        rem = (2*(imag*first-real*second)+norm)//(2*norm)
        left, right = right,(real-quot*first+rem*second,imag-quot*second-rem*first)
    return left


def verify(center, triple, weights):
    roots = [(isqrt((center+real)//2),isqrt((center-real)//2)) for real,imag in triple]
    assert all(2*first*second==imag for (first,second),(_,imag) in zip(roots,triple))
    divisors, numerators = [], []
    for flip in (-1,0,1,2):
        points = [(second,first) if idx==flip else (first,second) for idx,(first,second) in enumerate(roots)]
        first,second = gaussian_gcd(gaussian_gcd(points[0],points[1]),points[2]); divisor = first**2+second**2
        numerator = sum(weight*(real**2-imag**2) for weight,(real,imag) in zip(weights,points))
        assert numerator and numerator%divisor**2==0
        divisors.append(divisor);numerators.append(numerator//divisor**2)
    assert prod(divisors)==center
    terms = sorted(((abs(weight),weight*point[1]) for weight,point in zip(weights,triple)))
    aa,bb = terms[0][1],terms[1][1]
    rhs = 3*center**2-4*(aa**2+aa*bb+bb**2) if terms[2][0]==1 else -4*(aa-bb)**2
    assert prod(numerators)==rhs
    return divisors,numerators


def audit(bound):
    count = 0; examples = {}
    for center, rows in directions(bound).items():
        for triple in combinations(rows,3):
            offsets = [point[1] for point in triple]
            if 0 in offsets or len(set(offsets))!=3 or gcd(center,*offsets)!=1:
                continue
            for base in ((1,1,1),(1,1,2),(1,2,1),(2,1,1)):
                for signs in product((1,-1), repeat=2):
                    weights=(base[0],base[1]*signs[0],base[2]*signs[1]);
                    if sum(val*weight for val,weight in zip(offsets,weights))==0:
                        data=verify(center,triple,weights);count+=1;examples.setdefault(max(base),(center,data))
    return count,examples


if __name__=='__main__':
    print(audit(200000))
