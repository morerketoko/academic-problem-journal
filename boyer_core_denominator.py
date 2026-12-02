from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
from sys import argv


def directions(limit):
    result = {}
    for outer in range(2, isqrt(limit)+1):
        for inner in range(1+outer%2, outer, 2):
            hyp = outer**2+inner**2
            if hyp>limit or gcd(outer, inner)!=1:
                continue
            first, second = outer**2-inner**2, 2*outer*inner
            result.setdefault(hyp, set()).add((Fraction(first**2-second**2, hyp**2), Fraction(2*first*second, hyp**2)))
    return result


def check(limit):
    by_hyp = directions(limit)
    points = [point for group in by_hyp.values() for point in group]
    rectangles = semiprimes = 0
    for (real, imag), (other, sine) in combinations(points, 2):
        vals = sorted({abs(val) for val in (imag, sine, real*sine+imag*other, imag*other-real*sine) if val})
        assert all(small+mid!=large for small, mid, large in combinations(vals, 3))
        rectangles += 1
    primes = [num for num in by_hyp if all(num%div for div in range(2,isqrt(num)+1))]
    for left, right in combinations(primes, 2):
        if left*right>limit:
            continue
        (real, imag), = by_hyp[left]
        (other, sine), = by_hyp[right]
        expected = {abs(imag*other+real*sine),abs(imag*other-real*sine)}
        assert expected == {val for _,val in by_hyp[left*right]}
        semiprimes += 1
    return len(points), rectangles, semiprimes


if __name__=='__main__':
    print(check(int(argv[1]) if len(argv)>1 else 2000))
