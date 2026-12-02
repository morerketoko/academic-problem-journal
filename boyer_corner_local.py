from math import gcd
from sys import argv

from sympy import factorint


BAD = {13: {2, 6, 7, 11}, 19: {7, 8, 11, 12}, 59: {9, 13, 46, 50}}


def obstruction(num, den):
    assert min(num, den) > 0 and gcd(num, den) == 1
    bad = set()
    if num % 4 == 2 or den % 4 == 2:
        bad.add(2)
    for prime, residues in BAD.items():
        if den % prime and num * pow(den, -1, prime) % prime in residues:
            bad.add(prime)
    for value in (2*den**2-num**2, 2*num**2-den**2):
        for prime, exponent in factorint(abs(value)).items():
            if prime % 24 not in (7, 17):
                continue
            unit = value // prime**exponent
            square = exponent % 2 == 0 and pow(unit, (prime-1)//2, prime) == 1
            if not square and not (prime % 24 == 17 and exponent % 4 == 0):
                bad.add(prime)
    return bad


def audit(bound):
    assert obstruction(3, 1) == {7, 17} and not obstruction(4, 3)
    total = allowed = 0
    for num in range(1, bound+1):
        for den in range(1, bound+1):
            if gcd(num, den) != 1:
                continue
            total += 1
            bad = obstruction(num, den)
            if num != den and not bad:
                allowed += 1
    print('height, total, locally allowed nondegenerate ratios, excluded incl. w=1:', bound, total, allowed, total-allowed)


if __name__ == '__main__':
    audit(int(argv[1]) if len(argv) > 1 else 100)
