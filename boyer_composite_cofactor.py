from functools import cache
from itertools import combinations
from math import gcd, isqrt
from sys import argv

from sympy import factorint

from boyer_common_factor import directions
from boyer_gaussian import mul, square
from boyer_search import parameters
from boyer_thin_finite import inspect, represent


@cache
def square_prime_factors(norm):
    return tuple(int(prime) for prime, exp in factorint(norm).items() if exp>=2 and prime%4==1)


def run(bound):
    if not 1<=bound<=1000000:
        raise ValueError('prior all-unit certificate requires cofactor at most 1000000')
    counts = [0]*5
    largest = 0
    six = None
    hits = set()
    for cofactor, rows in directions(bound).items():
        if len(rows)<2 or any(prime%4!=1 for prime in factorint(cofactor)):
            continue
        counts[0] += 1
        limit = 36*cofactor**3
        for left,right in combinations(rows,2):
            counts[1] += 1
            candidates = set()
            for first,second in ((1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1)):
                re = first*left[0]+second*right[0]
                im = first*left[1]+second*right[1]
                candidates.update(square_prime_factors(re*re+im*im))
            for prime in sorted(candidates):
                if cofactor%prime==0:
                    continue
                counts[2] += 1
                rotation = mul(represent(prime),represent(prime))
                direction = mul(rotation,rotation)
                power = prime**2
                while power<=limit:
                    center = power*cofactor
                    if center%24==1 and not square(center):
                        counts[3] += 1
                        largest=max(largest,center)
                        a,b = (abs(mul(direction,row)[1]) for row in (left,right))
                        if a and b and a!=b:
                            for major,minor in parameters(a,b):
                                if len({major,minor,major+minor,abs(major-minor)}-{0})!=4 or gcd(center,gcd(major,minor))!=1:
                                    continue
                                remaining = {major,minor,major+minor,abs(major-minor)}-{a,b}
                                if not any(d%prime**2==0 and square(center+d) and square(center-d) for d in remaining):
                                    continue
                                counts[4] += 1
                                if six is None:
                                    six = (center,major,minor)
                                hits.update(inspect(center,a,b))
                                break
                    power *= prime
                    direction = mul(direction,rotation)
    return counts,largest,six,sorted(hits)


if __name__=='__main__':
    print(run(int(argv[1])))
