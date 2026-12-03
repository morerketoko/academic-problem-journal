from math import isqrt


def check(prime):
    squares = {root*root % prime for root in range(prime)}
    nonresidue = next(value for value in range(1, prime) if value not in squares)
    positions = [(row, col) for row in (-1, 0, 1) for col in (-1, 0, 1)]
    for anchor, limit in [((0, 0), 6), ((-1, -1), 6), ((-1, 0), 7)]:
        for horiz, vert in [(1, slope) for slope in range(prime)] + [(0, 1)]:
            for scalar in (1, nonresidue):
                misses = {(row, col) for row, col in positions if scalar*(
                    (row-anchor[0])*horiz + (col-anchor[1])*vert) % prime not in squares}
                assert 9-len(misses) <= limit
                if len(misses) == 2:
                    assert len(misses & {(-1,-1), (-1,1)}) == 1
                    assert len(misses & {(0,0), (1,0)}) == 1


primes = [value for value in range(3, 400, 8)
          if all(value % divisor for divisor in range(2, isqrt(value)+1))]
for prime in primes:
    check(prime)
print(f'Checked all directions at {len(primes)} primes.')
