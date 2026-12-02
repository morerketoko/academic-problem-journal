from math import isqrt


def slopes(prime):
    squares = {num*num % prime for num in range(1, prime)}
    count = sum(all((num+step) % prime in squares for step in (-1, 0, 1)) for num in range(prime))
    order = 1 + sum(1 if not (val := (num**3-num) % prime) else 2*int(val in squares) for num in range(prime))
    assert 8*count == order-12-4*(1 if 2 in squares else -1)
    return count, order


def lifts(prime):
    modulus = prime**2
    squares = {num*num % modulus for num in range(modulus)}
    nonsquare = next(num for num in range(2, prime) if pow(num, (prime-1)//2, prime) != 1)
    admitted = 0
    for center in (prime, prime*nonsquare):
        for first in range(modulus):
            for second in range(modulus):
                if first % prime == second % prime == 0:
                    continue
                offsets = (first, second, first+second, first-second)
                pairs = [[(center+sign*off) % modulus in squares for sign in (-1, 1)] for off in offsets]
                if sum(map(sum, pairs)) < 7:
                    continue
                admitted += 1
                partial, = [idx for idx, pair in enumerate(pairs) if sum(pair) == 1]
                assert offsets[partial] % prime == 0 and (prime == 17 or partial < 2)
                assert any((center+sign*offsets[partial]) % modulus == 0 for sign in (-1, 1))
    return admitted


if __name__ == '__main__':
    exceptional = []
    checked = 0
    for prime in range(5, 2001, 4):
        if any(prime % div == 0 for div in range(2, isqrt(prime)+1)):
            continue
        checked += 1
        if slopes(prime)[0] == 0:
            exceptional.append(prime)
    assert exceptional == [5, 13, 17]
    print('primes:', checked, 'exceptional:', exceptional)
    for prime in exceptional:
        print(prime, slopes(prime), 'admitted lifts:', lifts(prime))
