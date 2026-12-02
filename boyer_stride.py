from math import gcd, isqrt
from sys import argv


def divisors(number):
    values = [1]
    prime = 2
    while prime * prime <= number:
        if number % prime == 0:
            old = values[:]
            power = 1
            while number % prime == 0:
                power *= prime
                number //= prime
                values.extend(divisor * power for divisor in old)
        prime = 3 if prime == 2 else prime + 2
    if number > 1:
        values += [number * divisor for divisor in values]
    return values


def lower_squares(stride):
    half_product = stride // 4
    return {(half_product // divisor - divisor)**2 for divisor in divisors(half_product)
            if divisor**2 <= half_product and gcd(half_product // divisor - divisor, 6) == 1}


def possible_strides(bound):
    values = set()
    major = 2
    while 4 * major * (major**2 - 1) <= bound:
        for minor in range(1 + major % 2, major, 2):
            if gcd(major, minor) != 1:
                continue
            base = 4 * major * minor * (major**2 - minor**2)
            for scale in range(1, isqrt(bound // base) + 1):
                if gcd(scale, 6) == 1:
                    values.add(base * scale**2)
        major += 1
    return values


def scan(stride):
    adjacent = lower_squares(stride)
    complete = {low + stride for low in adjacent if low + stride in adjacent}
    if not complete:
        return set(), 0
    doubles = lower_squares(2 * stride)
    partial = adjacent | {low + stride for low in adjacent} | {low + stride for low in doubles}
    matches = set()
    for anchor in complete:
        for other in partial:
            delta = abs(other - anchor)
            for jump in {delta, delta // 2}:
                if not jump or delta % jump or jump % 24:
                    continue
                if jump == stride or jump == 2*stride or stride == 2*jump:
                    continue
                for center in (anchor-jump, anchor, anchor+jump):
                    if center <= 0 or abs(other-center) > jump or gcd(center, gcd(stride, jump)) != 1:
                        continue
                    cells = [center + horizontal*stride + vertical*jump
                             for vertical in (-1, 0, 1) for horizontal in (-1, 0, 1)]
                    if sum(value >= 0 and isqrt(value)**2 == value for value in cells) >= 7:
                        matches.add((center, max(jump, stride), min(jump, stride)))
    return matches, len(complete)


if __name__ == '__main__':
    bound = int(argv[1]) if len(argv) > 1 else 240000
    assert lower_squares(24) == {1, 25}
    fixture = (373**2, 360721, 205**2, 289**2, 425**2, 527**2, 565**2, 23**2, 222121)
    lines = ((0,1,2),(3,4,5),(6,7,8),(0,3,6),(1,4,7),(2,5,8),(0,4,8),(2,4,6))
    assert {sum(fixture[index] for index in line) for line in lines} == {541875}
    assert len(set(fixture)) == 9 and sum(isqrt(cell)**2 == cell for cell in fixture) == 7
    assert {abs(fixture[index]-fixture[4]) for index in (0,2,6,8)} == {138600,41496}
    hits = set()
    anchors = 0
    for stride in possible_strides(bound):
        matches, counted = scan(stride)
        hits.update(matches)
        anchors += counted
    print('stride bound:', bound, 'complete anchors:', anchors, 'primitive hits:', sorted(hits))
    if bound >= 41496:
        assert (180625, 138600, 41496) in hits
