from collections import defaultdict
from itertools import combinations, product
from math import gcd, isqrt
from sys import argv

from boyer_gaussian import examine, mul
from boyer_thin_finite import represent


def prime_table(bound):
    sieve = bytearray([1])*(bound+1)
    sieve[:2] = bytes(2)
    for prime in range(2,isqrt(bound)+1):
        if sieve[prime]:
            sieve[prime**2::prime] = bytes((bound-prime**2)//prime+1)
    return sieve


def norms(bound):
    groups = defaultdict(list)
    for real in range(1,isqrt(bound)+1):
        for imag in range((real+1)%2,isqrt(bound-real**2)+1,2):
            groups[real**2+imag**2].append((real,imag))
    return groups


def recover(cofactor,roots,sieve):
    candidates = set()
    for triple in combinations([mul(root,root) for root in roots],3):
        for pattern in ((1,1,1),(2,1,1),(1,2,1),(1,1,2)):
            for sign,other in product((-1,1),repeat=2):
                coeffs = (pattern[0],sign*pattern[1],other*pattern[2])
                real,imag = (sum(value*coeff for value,coeff in zip(axis,coeffs)) for axis in zip(*triple))
                common = gcd(real,imag)
                if not common:
                    raise AssertionError('unexpected vanishing coefficient')
                norm = (real//common)**2+(imag//common)**2
                prime = isqrt(norm)
                if prime**2==norm and sieve[prime] and cofactor%prime and prime*cofactor%24==1:
                    candidates.add(prime)
    return candidates


def run(bound):
    sieve = prime_table(4*bound)
    groups = norms(bound)
    checked = projections = audits = positive_audits = 0
    hits = set()
    for cofactor,roots in groups.items():
        if len(roots)<3:
            continue
        checked += 1
        primes = recover(cofactor,roots,sieve)
        if cofactor<=150:
            for prime in range(5,min(4*cofactor,5000//cofactor)+1,4):
                center = prime*cofactor
                if not sieve[prime] or cofactor%prime==0 or center%24!=1:
                    continue
                offsets = [center-low**2 for low in range(isqrt(center)+1) if low**2<center and isqrt(2*center-low**2)**2==2*center-low**2]
                for left,middle,right in combinations(sorted(offsets),3):
                    if right in (left+middle,2*left+middle,left+2*middle) or left+right==2*middle:
                        assert prime in primes
                audits += 1
        for prime in primes:
            projections += 1
            center = cofactor*prime
            unit = mul((1,1),represent(prime))
            full = {abs(center-mul(unit,root)[0]**2) for root in roots}-{0}
            if center <= 10000000:
                direct = {center-low**2 for low in range(isqrt(center)+1) if low**2<center and isqrt(2*center-low**2)**2==2*center-low**2}
                assert direct == full
                positive_audits += 1
            hits.update(hit for hit in examine(center,full) if gcd(*hit)==1)
    print('cofactor bound:',bound,'cofactors with >=3 representations:',checked,'candidate pairs:',projections,'small direct audits:',audits,'complete offset audits:',positive_audits,'primitive seven-square hits:',sorted(hits))


if __name__ == '__main__':
    run(int(argv[1]) if len(argv)>1 else 10000)
