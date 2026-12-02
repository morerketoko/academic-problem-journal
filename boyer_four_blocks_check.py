import math
from itertools import combinations, product



def ggcd(left, right):
    while right != (0, 0):
        real, imag = left
        other, cross = right
        norm = other*other + cross*cross
        quot = (2*(real*other + imag*cross) + norm) // (2*norm)
        twist = (2*(imag*other - real*cross) + norm) // (2*norm)
        left, right = right, (real-quot*other+twist*cross, imag-quot*cross-twist*other)
    return left


def check():
    count = mixed = 0
    for norm in (65, 1105, 25345, 5**3*13*17, 5**4*13**2):
        rows = []
        for real in range(1, math.isqrt(norm)+1):
            rem = norm - real*real
            imag = math.isqrt(rem)
            if imag*imag == rem:
                rows.append((real, imag))
        for triple in combinations(rows, 3):
            if any(math.gcd(math.gcd(*left), math.gcd(*right)) != 1 for left,right in combinations(triple,2)):
                continue
            blocks = []
            for first, second in product((-1, 1),repeat=2):
                common = ggcd(ggcd(triple[0],(triple[1][0],first*triple[1][1])),(triple[2][0],second*triple[2][1]))
                blocks.append(sum(coord**2 for coord in common))
            assert math.prod(blocks) == norm
            count += 1
            mixed += any(math.gcd(left,right)>1 for left,right in combinations(blocks,2))
    return count, mixed


if __name__ == '__main__':
    print(check())
