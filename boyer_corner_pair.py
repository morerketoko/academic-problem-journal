from math import gcd, isqrt
from sys import argv

from boyer_corner_local import BAD


def values(num, den, top, bottom):
    first, second = num * top, den * bottom
    center = first**2 + second**2
    delta = 2 * first * second
    mid = 2 * center - (num * bottom)**2 - (den * top)**2
    return mid, delta, center


def residue(num, den, prime):
    return num * pow(den, -1, prime) % prime if den % prime else prime


def masktable(ratios, prime):
    size = (len(ratios) + 7) // 8
    classes = [bytearray(size) for _ in range(prime + 1)]
    for idx, pair in enumerate(ratios):
        classes[residue(*pair, prime)][idx // 8] |= 1 << (idx % 8)
    groups = [int.from_bytes(group, 'little') for group in classes]
    reps = [(idx, 1) for idx in range(prime)] + [(1, 0)]
    squares = {idx**2 % prime for idx in range(prime)}
    masks = []
    for left in reps:
        row = 0
        for right, group in zip(reps, groups):
            mid, delta, _ = values(*left, *right)
            if all((mid + sign * delta) % prime in squares for sign in (-1, 0, 1)):
                row |= group
        masks.append(row)
    return masks


def search(bound, primes):
    ratios = [(num, den) for num in range(2, bound + 1) for den in range(1, num)
              if gcd(num, den) == 1 and num % 4 != 2 and den % 4 != 2
              and all(residue(num, den, prime) not in bad for prime, bad in BAD.items())
              and all(not any(val % prime == 0 and val % (prime**2) for val in
                              (2*num*num-den*den, 2*den*den-num*num)) for prime in (7, 17, 31, 41))]
    tables = [(prime, masktable(ratios, prime)) for prime in primes]
    remaining = degenerate = 0
    hits = []
    limit = (1 << len(ratios)) - 1
    for idx, (num, den) in enumerate(ratios):
        for top, bottom in ((num, den), (den, num)):
            active = limit ^ ((1 << idx) - 1)
            for prime, masks in tables:
                active &= masks[residue(top, bottom, prime)]
                if not active:
                    break
            while active:
                bit = active & -active
                active ^= bit
                right = ratios[bit.bit_length() - 1]
                mid, delta, center = values(top, bottom, *right)
                remaining += 1
                if not all(val >= 0 and isqrt(val)**2 == val for val in (mid-delta, mid, mid+delta)):
                    continue
                cells = {center + row*(mid-center) + col*delta for row in (-1, 0, 1) for col in (-1, 0, 1)}
                if len(cells) < 9:
                    degenerate += 1
                else:
                    hits.append((top, bottom, *right, sorted(cells)))
    return len(ratios), remaining, degenerate, hits


if __name__ == '__main__':
    primes = [11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71]
    print(search(int(argv[1]), primes))
