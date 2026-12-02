from collections import defaultdict
from fractions import Fraction as Rat
from itertools import combinations
from math import gcd, isqrt, lcm


def split_area(area):
    kernel, scale, divisor = 1, 1, 2
    while divisor * divisor <= area:
        exponent = 0
        while area % divisor == 0:
            area //= divisor
            exponent += 1
        kernel *= divisor ** (exponent % 2)
        scale *= divisor ** (exponent // 2)
        divisor = 3 if divisor == 2 else divisor + 2
    return kernel * area, scale


def add(kernel, first, second):
    left, high = first
    right, low = second
    if left == right and high == -low:
        return None
    slope = ((3*left**2 - kernel**2)/(2*high) if left == right
             else (high-low)/(left-right))
    new = slope**2 - left - right
    return new, slope*(left-new)-high


def middle(kernel, point):
    abscissa, ordinate = point
    assert ordinate**2 == abscissa**3 - kernel**2 * abscissa
    return ((abscissa**2 + kernel**2)/(2*ordinate))**2


def is_square(value):
    return value >= 0 and isqrt(value.numerator)**2 == value.numerator and isqrt(value.denominator)**2 == value.denominator


def study(limit=40):
    seeds = defaultdict(set)
    for major in range(2, limit+1):
        for minor in range(1+major%2, major, 2):
            if gcd(major, minor) != 1:
                continue
            kernel, scale = split_area(major*minor*(major**2-minor**2))
            abscissa = Rat(kernel*major, minor)
            ordinate = Rat(kernel*scale, major*minor) * abscissa
            seeds[kernel].add((abscissa, ordinate))
    hits = set()
    pairs = 0
    largest = 0
    for kernel, original in seeds.items():
        points = set(original)
        for point in original:
            current = point
            for _ in range(5):
                current = add(kernel, current, point)
                if current is None or not current[1]:
                    break
                points.add(current)
        for first, second in combinations(original, 2):
            for other in (second, (second[0], -second[1])):
                result = add(kernel, first, other)
                if result and result[1]:
                    points.add(result)
        mids = {middle(kernel, point) for point in points}
        assert all(all(is_square(mid + sign*kernel) for sign in (-1,0,1)) for mid in mids)
        for first, second in combinations(sorted(mids), 2):
            pairs += 1
            for third in (2*first-second, 2*second-first, (first+second)/2):
                center = (first+second+third)/3
                jump = max(first, second, third)-center
                if jump in (kernel, 2*kernel, Rat(kernel,2)):
                    continue
                largest = max(largest, center.denominator.bit_length())
                if not any(is_square(third+sign*kernel) for sign in (-1,0,1)):
                    continue
                denom = lcm(center.denominator,jump.denominator)
                triple = [int(num*denom) for num in (center,kernel,jump)]
                common = gcd(*triple)
                norm, *diffs = [num//common for num in triple]
                large, small = sorted(diffs, reverse=True)
                cells = [norm+hor*large+ver*small for hor in (-1,0,1) for ver in (-1,0,1)]
                assert len(set(cells)) == 9 and sum(is_square(num) for num in cells) >= 7
                hits.add((norm,large,small))
    print('kernels:',len(seeds),'pairs:',pairs,'max denominator bits:',largest,'hits:',sorted(hits))
    assert (180625,138600,41496) in hits


if __name__ == '__main__':
    study()
