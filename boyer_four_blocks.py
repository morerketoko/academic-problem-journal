import bisect
import math
import sys
from itertools import product

from boyer_gaussian import examine, mul, splits
from boyer_prime_power import split_primes


def residual(bound, cutoff):
    limit = (bound - 1) // cutoff
    primes = dict(split_primes(limit))
    blocks = [1]
    for prime in primes:
        extra = []
        power = prime
        while power <= limit:
            extra.extend(unit * power for unit in blocks if unit * power <= limit)
            power *= prime
        blocks.extend(extra)
    blocks.sort()
    centers = set()
    for pos, first in enumerate(blocks):
        if first**4 > bound:
            break
        for mid in range(pos, len(blocks)):
            second = blocks[mid]
            pair = first * second
            if pair * second**2 > bound:
                break
            start = max(mid, bisect.bisect_right(blocks, cutoff // pair))
            for idx in range(start, len(blocks)):
                third = blocks[idx]
                triple = pair * third
                if triple * third > bound:
                    break
                for last in blocks[idx:bisect.bisect_right(blocks, bound // triple)]:
                    center = triple * last
                    if center % 24 == 1 and math.isqrt(center)**2 != center:
                        centers.add(center)
    return primes, centers


def inspect(bound, cutoff):
    primes, centers = residual(bound, cutoff)
    hits = set()
    for center in centers:
        norm = center
        reps = [(1, 0)]
        for prime, pair in primes.items():
            if norm % prime:
                continue
            exponent = 0
            while norm % prime == 0:
                norm //= prime
                exponent += 1
            reps = [mul(left,right) for left,right in product(reps,splits(*pair,exponent))]
            if norm == 1:
                break
        assert norm == 1
        full = {abs(2*real*imag) for real,imag in reps} - {0}
        hits.update(grid for grid in examine(center, full) if math.gcd(*grid)==1)
    return len(centers), sorted(hits)


if __name__ == '__main__':
    print(inspect(int(sys.argv[1]), int(sys.argv[2])))
