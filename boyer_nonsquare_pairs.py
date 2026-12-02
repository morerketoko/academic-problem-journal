import math
import sys
from array import array
from collections import defaultdict
from itertools import combinations


def groups(bound):
    scale = array('I', [1]) * (bound + 1)
    for root in range(2, math.isqrt(bound) + 1):
        square = root * root
        for value in range(square, bound + 1, square):
            scale[value] = root
    classes = defaultdict(list)
    for low in range(1, math.isqrt(bound) + 1, 2):
        if low % 3 == 0:
            continue
        for high in range(low + 2, math.isqrt(2 * bound - low * low) + 1, 2):
            if high % 3 == 0 or math.gcd(low, high) != 1:
                continue
            norm = (low * low + high * high) // 2
            factor = scale[norm]
            core = norm // (factor * factor)
            if core % 24 == 1 and core != 1:
                classes[core].append((factor, norm - low * low))
    return classes


def offsets(left, right):
    return ((left, right), ((left + right) // 2, (left - right) // 2),
            (left, left + right), (left, left - right),
            (right, right + left), (right, right - left))


def scan(bound):
    classes = groups(bound)
    checked = six = maximum = 0
    hits = set()
    for core, group in classes.items():
        for (factor1, delta1), (factor2, delta2) in combinations(group, 2):
            height = math.lcm(factor1, factor2)
            center = core * height**2
            left = delta1 * (height // factor1)**2
            right = delta2 * (height // factor2)**2
            maximum = max(center, maximum)
            for major, minor in offsets(left, right):
                size = tuple(sorted(map(abs, (major, minor, major+minor, major-minor))))
                if size[0] == 0 or len(set(size)) != 4:
                    continue
                rest = [value for value in size if value not in (left, right)]
                checked += 1
                complete = singleton = False
                for delta in rest:
                    upper, lower = center + delta, center - delta
                    top = math.isqrt(upper)**2 == upper
                    bottom = lower >= 0 and math.isqrt(lower)**2 == lower
                    if complete and (top or bottom) or singleton and top and bottom:
                        hits.add((center, *sorted(map(abs, (major, minor)), reverse=True)))
                    complete |= top and bottom
                    singleton |= top or bottom
                six += complete
    return len(classes), sum(map(len, classes.values())), checked, six, maximum, sorted(hits)


if __name__ == '__main__':
    print(scan(int(sys.argv[1])))
