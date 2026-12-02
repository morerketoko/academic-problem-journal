from math import isqrt
from sys import argv

from sympy import factorint

from boyer_prime_power import split_primes
from boyer_gaussian import mul, square
from boyer_search import parameters


def candidates(single, factor):
    real, imag = factor
    first = real**2-imag**2
    second = 2*real*imag
    factors = (first,second,first**2+9*second**2,9*first**2+second**2)
    divisors = {int(prime) for number in factors for prime in factorint(number)}
    return sorted(prime for prime in divisors if prime != single and prime%4 == 1
                  and any(number%(prime**2)==0 for number in factors)
                  and (single%24 == 1 or single*prime%24 == 1))


def audit(single, prime, exponent):
    center = single*prime**exponent
    if center%24 != 1:
        return
    full = [center-root**2 for root in range(isqrt(center)+1)
            if root**2 < center and isqrt(2*center-root**2)**2 == 2*center-root**2]
    primitive = [offset for offset in full if offset%prime]
    assert len(primitive) == 2
    left,right = primitive
    return any((factor*left+sign*other*right)%(prime**2) == 0 for factor,other in ((1,1),(2,1),(1,2)) for sign in (-1,1))


def run(bound):
    primes = dict(split_primes(bound))
    eliminated, pairs, checks = [], [], 0
    for single, factor in sorted(primes.items()):
        allowed = candidates(single,factor)
        if not allowed:
            eliminated.append(single)
        pairs.extend((single,prime) for prime in allowed)
        for prime in primes:
            if single == prime:
                continue
            for exponent in (2,3,4):
                if single*prime**exponent > 300000:
                    break
                relation = audit(single,prime,exponent)
                if relation is not None:
                    checks += 1
                    assert relation == (prime in allowed)
    print('single-exponent primes:',len(primes),'fully excluded:',len(eliminated),'surviving ordered pairs:',len(pairs),'direct modular audits:',checks)
    print('first exclusions:',eliminated[:25], 'first survivors:',pairs[:10])
    assert candidates(5,(2,1)) == []
    hits = set()
    cases = 0
    for single,prime in pairs:
        factor = next(rep for number,rep in split_primes(prime) if number==prime)
        real,imag = primes[single]
        unit,center = (1,1),single
        for exponent in range(1,1025):
            unit = mul(unit,factor)
            center *= prime
            if exponent<2 or center%24!=1:
                continue
            cases += 1
            left,right = (abs(mul(unit,(real,sign*imag))[0]**2-center) for sign in (-1,1))
            for big,small in parameters(left,right):
                big,small = max(big,small),min(big,small)
                if not small or big in (small,2*small) or big%24 or small%24:
                    continue
                missing = [offset for offset in (big,small,big+small,big-small) if offset not in (left,right)]
                if sum(square(center+sign*offset) for sign in (-1,1) for offset in missing)>=3:
                    hits.add((center,big,small))
    print('eligible centers through exponent 1024:',cases,'seven-square hits:',sorted(hits))


if __name__ == '__main__':
    run(int(argv[1]) if len(argv)>1 else 1000)
