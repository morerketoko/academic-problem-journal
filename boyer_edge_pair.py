from math import gcd, isqrt
from sys import argv


def forms(num, den, top, bottom):
    center = (den*bottom)**2 + (2*num*top)**2
    delta = 4*num*den*top*bottom
    mid = 2*center - (num*bottom - den*top)**2
    return mid, delta, center


def chart(num, den, prime, modulus):
    if den % prime:
        return num*pow(den, -1, modulus) % modulus
    return modulus + (den*pow(num, -1, modulus) % modulus)//prime


def local(prime, modulus):
    reps = [(idx, 1) for idx in range(modulus)] + [(1, idx) for idx in range(0, modulus, prime)]
    squares = {idx*idx % modulus for idx in range(modulus)}
    allowed = []
    for left in reps:
        row = []
        for idx, right in enumerate(reps):
            mid, delta, _ = forms(*left, *right)
            if all((mid + sign*delta) % modulus in squares for sign in (-1, 0, 1)):
                row.append(idx)
        allowed.append(row)
    return allowed


def search(bound, places):
    rules = [(prime, modulus, local(prime, modulus)) for prime, modulus in places]
    tests = [(prime, modulus, table) for prime, modulus, table in rules if not all(table)]
    ratios = [(num, den) for num in range(1, bound+1) for den in range(1, bound+1) if gcd(num, den)==1
              and all(table[chart(num, den, prime, modulus)] for prime, modulus, table in tests)]
    tables = []
    for prime, modulus, ruleset in rules:
        groups = [bytearray((len(ratios)+7)//8) for _ in ruleset]
        for idx, pair in enumerate(ratios):
            groups[chart(*pair, prime, modulus)][idx//8] |= 1 << (idx%8)
        groups = [int.from_bytes(group, 'little') for group in groups]
        tables.append((prime, modulus, [sum(groups[pos] for pos in row) for row in ruleset]))
    limit = (1 << len(ratios))-1
    candidates = degenerate = 0
    hits = []
    for idx, (num, den) in enumerate(ratios):
        for signed in (num, -num):
            active = limit ^ ((1 << idx)-1)
            for prime, modulus, masks in tables:
                active &= masks[chart(signed, den, prime, modulus)]
                if not active:
                    break
            while active:
                bit = active & -active
                active ^= bit
                right = ratios[bit.bit_length()-1]
                mid, delta, center = forms(signed, den, *right)
                candidates += 1
                if not all(val >= 0 and isqrt(val)**2 == val for val in (mid-delta, mid, mid+delta)):
                    continue
                cells = {center + row*(mid-center) + col*delta for row in (-1, 0, 1) for col in (-1, 0, 1)}
                if len(cells)<9:
                    degenerate += 1
                else:
                    hits.append((signed, den, *right, sorted(cells)))
    return len(ratios), candidates, degenerate, hits


if __name__ == '__main__':
    places = [(2, 128), (3, 27)] + [(prime, prime) for prime in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)]
    print(search(int(argv[1]), places))
