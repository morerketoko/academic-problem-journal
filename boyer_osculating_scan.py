import math
import sys


def form(num, den):
    coeff = (1, 0, -10, 32, 47, -96, -108, -32, 111, 96, 22, 0, 1)
    value, scale = coeff[0], den
    for term in coeff[1:]:
        value = value*num + term*scale
        scale *= den
    return value


def scan(bound):
    assert all(form(odd, 1) % 512 == 64 for odd in range(1, 512, 2))
    width = 2*bound+1
    full = (1 << width)-1
    tables = []
    for prime in (17, 23, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        squares = {num*num % prime for num in range(prime)}
        repeat = ((1 << (((width+prime-1)//prime)*prime))-1)//((1 << prime)-1)
        rows = []
        for den in range(prime):
            pattern = sum(1 << idx for idx in range(prime) if (den or (idx-bound)%prime) and form(idx-bound, den)%prime in squares and form(-den,idx-bound)%prime in squares)
            rows.append((pattern*repeat)&full)
        tables.append((prime, rows))
    checked, hits = 0, []
    for den in range(1, bound+1):
        candidates = full
        for prime, rows in tables:
            candidates &= rows[den%prime]
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            num = bit.bit_length()-1-bound
            if math.gcd(num,den)!=1:
                continue
            checked += 1
            if all(val >= 0 and math.isqrt(val)**2==val for val in (form(num,den),form(-den,num))):
                hits.append((num,den))
    return checked, hits


if __name__ == '__main__':
    print(scan(int(sys.argv[1])))
