from itertools import combinations, product
from math import isqrt
from sys import argv

from boyer_common_factor import scan


def norms(limit):
    primes = []
    for prime in range(5, limit+1, 4):
        if any(prime % divisor == 0 for divisor in range(3, isqrt(prime)+1, 2)):
            continue
        real, imag = next((real, isqrt(prime-real**2)) for real in range(1, isqrt(prime)+1)
                          if isqrt(prime-real**2)**2 == prime-real**2)
        primes.append((prime, real, imag))
    for (first, aa, bb), (second, cc, dd) in combinations(primes, 2):
        rows = []
        for sign, other in product((-1, 1), repeat=2):
            real, imag = aa*cc-sign*other*bb*dd, aa*other*dd+sign*bb*cc
            rows.append((real**2-imag**2, 2*real*imag))
        yield first*second, rows


if __name__ == '__main__':
    print(scan(None, norm_rows=norms(int(argv[1]))))
