from functools import cache
from math import isqrt
from sys import argv

from boyer_gaussian import mul, square
from boyer_prime_power import split_primes
from boyer_search import parameters
from boyer_thin_centers import candidates


@cache
def represent(prime):
    for imag in range(1,isqrt(prime//2)+1):
        real = isqrt(prime-imag**2)
        if real**2+imag**2 == prime:
            return real,imag
    raise ValueError(prime)


def inspect(center, left, right):
    hits = set()
    for first,second in parameters(left,right):
        big,small = sorted((first,second),reverse=True)
        cells = [center+hor*big+ver*small for hor in (-1,0,1) for ver in (-1,0,1)]
        if len(set(cells))==9 and sum(map(square,cells))>=7:
            hits.add((center,big,small))
    return hits


def run(bound):
    singles = pairs = centers = max_exponent = 0
    hits = set()
    for single,single_rep in split_primes(bound):
        singles += 1
        real,imag = single_rep
        for prime in candidates(single,single_rep):
            pairs += 1
            factor = represent(prime)
            power,unit,exponent = 1,(1,1),0
            while power*prime <= 324*single**5:
                exponent += 1
                power *= prime
                unit = mul(unit,factor)
                center = single*power
                if exponent<2 or center%24!=1:
                    continue
                centers += 1
                max_exponent = max(max_exponent,exponent)
                offsets = [abs(mul(unit,(real,sign*imag))[0]**2-center) for sign in (-1,1)]
                assert len(set(offsets)) == 2 and all(offset%prime for offset in offsets)
                hits.update(inspect(center,*offsets))
    assert (180625,138600,41496) in inspect(180625,138600,41496)
    print('q bound:',bound,'q tested:',singles,'prime pairs:',pairs,'eligible centers:',centers,'largest eligible e:',max_exponent,'hits:',sorted(hits))


if __name__ == '__main__':
    run(int(argv[1]) if len(argv)>1 else 1000)
