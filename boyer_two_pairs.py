import math
import sys


LAYOUTS = [((1, 1, 1), (1, -1, 1)), ((1, 1, 2), (1, -1, 2))]
for orientation in (False, True):
    for sign in (-1, 1):
        forms = ((1, sign, 1), (2, sign, 1))
        LAYOUTS.append(tuple((right, left, divisor) if orientation else (left, right, divisor) for left, right, divisor in forms))


def roots(bound):
    out = []
    for outer in range(2, math.isqrt(bound) + 1):
        for inner in range(1 + outer % 2, min(outer - 1, math.isqrt(bound - outer**2)) + 1, 2):
            if math.gcd(outer, inner) == 1:
                hyp = outer**2 + inner**2
                out.append((2 * (outer**2 - inner**2) * (2 * outer * inner), hyp**2))
    return sorted(out, key=lambda item: (item[1], item[0]))


def exact(first, second, layout):
    left, firstden = first
    right, secondden = second
    center, large, small = firstden * secondden, left * secondden, right * firstden
    if layout == 0:
        offsets = large, small
    elif layout == 1:
        offsets = (large + small) // 2, (large - small) // 2
    else:
        if layout >= 4:
            large, small = small, large
        sign = (-1, 1)[layout % 2]
        offsets = large, large + sign * small
    major, minor = sorted(map(abs, offsets), reverse=True)
    cells = {center + row * major + col * minor for row in (-1, 0, 1) for col in (-1, 0, 1)}
    if len(cells) == 9 and sum(value >= 0 and math.isqrt(value)**2 == value for value in cells) >= 7:
        factor = math.gcd(center, math.gcd(major, minor))
        return center // factor, major // factor, minor // factor


def scan(bound, primes):
    return scan_entries(roots(bound), primes)


def scan_entries(entries, primes):
    forms = sorted({(sign * aa, sign * bb, dd) for group in LAYOUTS for aa, bb, dd in group for sign in (1, -1)})
    indices = [[forms.index((sign * aa, sign * bb, dd)) for aa, bb, dd in group for sign in (1, -1)] for group in LAYOUTS]
    localsieve = []
    for prime in primes:
        values = [num * pow(den, -1, prime) % prime for num, den in entries]
        buckets = [bytearray((len(entries) + 7) // 8) for _ in range(prime)]
        for pos, value in enumerate(values):
            buckets[value][pos // 8] |= 1 << (pos % 8)
        groups = [(value, int.from_bytes(bucket, 'little')) for value, bucket in enumerate(buckets) if any(bucket)]
        squares = {value**2 % prime for value in range(prime)}
        table = {value: [sum(bits for other, bits in groups if (1 + (aa*value + bb*other)*pow(dd, -1, prime)) % prime in squares) for aa, bb, dd in forms] for value, _ in groups}
        localsieve.append((values, table))
    passed, hits = 0, set()
    for pos, first in enumerate(entries):
        masks = [(1 << pos) - 1] * len(forms)
        for values, table in localsieve:
            masks = [left & right for left, right in zip(masks, table[values[pos]])]
        for layout, group in enumerate(indices):
            seen = candidates = 0
            for idx in group:
                candidates |= seen & masks[idx]
                seen |= masks[idx]
            while candidates:
                bit = candidates & -candidates
                candidates ^= bit
                passed += 1
                hit = exact(first, entries[bit.bit_length() - 1], layout)
                if hit:
                    hits.add(hit)
    return len(entries), passed, sorted(hits)


if __name__ == '__main__':
    primes = [prime for prime in range(3, 177, 4) if all(prime % divisor for divisor in range(2, math.isqrt(prime) + 1))]
    print(scan(int(sys.argv[1]), primes), flush=True)
