import math
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations

from sympy import factorint

from boyer_common_factor import directions
from boyer_gaussian import examine, splits
from boyer_prime_power import split_primes


@lru_cache(maxsize=100000)
def repeated(value):
    return [(int(prime), int(power)//2) for prime, power in factorint(value).items() if prime%4 == 1 and power >= 2]


def scan(bound):
    primes = dict(split_primes(3*bound))
    tested = audits = largest = 0
    hits = set()
    for norm, rows in directions(bound).items():
        if len(rows) < 2 or any(prime%4 == 3 for prime in factorint(norm)):
            continue
        candidates = Counter()
        for (ax, ay), (bx, by) in combinations(rows, 2):
            for aa, bb in ((1, 1), (1, 2), (2, 1)):
                for sign in (-1, 1):
                    total = (aa*ax + sign*bb*bx)**2 + (aa*ay + sign*bb*by)**2
                    for prime, kmax in repeated(total):
                        if norm % prime:
                            candidates[prime] = max(candidates[prime], kmax)
        for prime, kmax in candidates.items():
            power = prime*prime
            exponent = 2
            while power <= 4*norm*prime**(2*kmax):
                center = norm*power
                if center%24 == 1 and math.isqrt(center)**2 != center:
                    full = {abs((real*real-imag*imag)*ay + 2*real*imag*ax) for real, imag in splits(*primes[prime], exponent) for ax, ay in rows} - {0}
                    if center <= 200000:
                        assert full == {center-low**2 for low in range(math.isqrt(center)+1) if math.isqrt(2*center-low**2)**2 == 2*center-low**2}
                        audits += 1
                    hits.update(grid for grid in examine(center, full) if math.gcd(*grid)==1)
                    largest = max(largest, center)
                    tested += 1
                power *= prime
                exponent += 1
    return tested, audits, largest, sorted(hits)


if __name__ == '__main__':
    print(scan(int(sys.argv[1])), flush=True)
