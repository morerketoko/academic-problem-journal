from collections import defaultdict
from itertools import combinations, product
from math import gcd, isqrt, prod
from sys import argv


def mul(left, right):
    aa, bb = left
    cc, dd = right
    return aa * cc - bb * dd, aa * dd + bb * cc


def axis(prime, bound):
    coord = next(real for real in range(1, isqrt(prime) + 1) if isqrt(prime - real * real)**2 == prime - real * real)
    base = (coord, isqrt(prime - coord * coord))
    step = mul(base, base)
    point = (1, 0)
    rows = []
    for level in range(bound + 1):
        real, imag = (part * prime**(bound - level) for part in point)
        rows.append((level % 2, (real, imag)))
        if level:
            rows.append((level % 2, (real, -imag)))
        point = mul(point, step)
    return rows


def layouts(first, second):
    yield (2*first, 2*second)
    yield (first+second, first-second)
    for one, two in [(first, second), (second, first)]:
        for sign in [-1, 1]:
            yield (2*one, 2*(one+sign*two))


def scan(primes, bound, details=False):
    den = prod(primes)**bound
    buckets = defaultdict(set)
    for row in product(*(axis(prime, bound) for prime in primes)):
        point = (1, 0)
        for parity, term in row:
            point = mul(point, term)
        buckets[tuple(parity for parity, term in row)].update(abs(value) for value in point if value)
    triples = set()
    for values in buckets.values():
        for left, right in combinations(values, 2):
            total, diff = left + right, abs(left - right)
            candidates = [total]
            if total % 2 == 0:
                candidates.extend([total // 2, diff // 2])
            for third in candidates:
                if third in values and third not in (left, right):
                    triples.add(tuple(sorted((left, right, third))))
    six = set()
    seven = set()
    for triple in triples:
        left, right, third = triple
        for major, minor in layouts(left, right):
            if 2*third not in map(abs, (major, minor, major+minor, major-minor)):
                continue
            center = 2*den
            factor = center + 2*left
            cells = {factor*(center + aa*major + bb*minor) for aa in [-1,0,1] for bb in [-1,0,1]}
            if len(cells) != 9:
                continue
            full = all(isqrt(factor*(center+sign*2*value))**2 == factor*(center+sign*2*value) for value in triple for sign in [-1,1])
            if full:
                divisor = gcd(center, major, minor)
                key = (center//divisor, *sorted((abs(major)//divisor,abs(minor)//divisor)))
                six.add(key)
                if sum(value >= 0 and isqrt(value)**2 == value for value in cells) >= 7:
                    seven.add(key)
    if details:
        print('six-square projective triples:', sorted(six))
    return sum(map(len, buckets.values())), len(triples), len(six), sorted(seven)


if __name__ == '__main__':
    print(scan(tuple(map(int, argv[2:])), int(argv[1])))
