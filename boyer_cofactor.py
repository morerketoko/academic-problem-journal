from itertools import product
from math import gcd, isqrt
from sys import argv

from sympy import factorint

from boyer_gaussian import examine, mul, splits, square
from boyer_prime_power import split_primes


def cofactor_scan(bound):
    primes = dict(split_primes(4*bound))
    tested = audited = cofactors = 0
    hits = set()
    for cofactor in range(1,bound+1,2):
        factors = factorint(cofactor)
        if any(prime not in primes for prime in factors):
            continue
        cofactors += 1
        reps = [(1,0)]
        for prime, power in factors.items():
            reps = [mul(left,right) for left,right in product(reps,splits(*primes[prime],power))]
        for prime, pair in primes.items():
            if prime > 4*cofactor or cofactor%prime==0:
                continue
            power, exponent = prime, 1
            while power<=36*cofactor**3:
                center = cofactor*power
                if center%24==1 and not square(center):
                    tested += 1
                    full = set()
                    for left,right in product(reps,splits(*pair,exponent)):
                        real,imag = mul(left,right)
                        full.add(abs(2*real*imag))
                    full.discard(0)
                    if center<=100000:
                        audited += 1
                        assert full=={center-root**2 for root in range(isqrt(center)+1) if square(2*center-root**2)}
                    hits.update(grid for grid in examine(center,full) if gcd(*grid)==1)
                exponent += 1
                power *= prime
    print('bound, cofactors, eligible factorizations, direct audits, primitive hits:',bound,cofactors,tested,audited,sorted(hits))


if __name__=='__main__':
    cofactor_scan(int(argv[1]) if len(argv)>1 else 1000)
