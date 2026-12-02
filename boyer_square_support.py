from itertools import product
from math import gcd, isqrt, prod
from sys import argv

from boyer_six_term_units import axis, mul
from boyer_two_pairs import scan_entries


def offsets(bounds):
    axes = []
    for prime, bound in bounds.items():
        if prime % 4 != 1 or any(prime % divisor == 0 for divisor in range(2, isqrt(prime)+1)) or bound < 1:
            raise ValueError((prime, bound))
        axes.append([point for parity, point in axis(prime, 2*bound) if parity == 0])
    den = prod(prime**(2*bound) for prime, bound in bounds.items())
    entries = set()
    for factors in product(*axes):
        point = (1, 0)
        for factor in factors:
            point = mul(point, factor)
        offset = abs(point[1])
        if offset:
            div = gcd(offset, den)
            entries.add((offset//div, den//div))
    assert 2*len(entries)+1 == prod(2*bound+1 for bound in bounds.values())
    return sorted(entries, key=lambda entry: (entry[1],entry[0]))


if __name__ == '__main__':
    box = dict(tuple(map(int, spec.split(':'))) for spec in argv[1:])
    primes = [prime for prime in range(3, 177, 4) if all(prime % div for div in range(2, isqrt(prime)+1))]
    print(scan_entries(offsets(box), primes))
