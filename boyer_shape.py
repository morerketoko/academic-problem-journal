from functools import reduce
from itertools import combinations
from math import gcd, isqrt


def forbidden(indices):
    for size in range(4, len(indices)+1):
        for subset in combinations(indices, size):
            stride = reduce(gcd, (item-subset[0] for item in subset[1:]))
            length = (subset[-1]-subset[0])//stride+1
            if length == size == 4:
                return True
            if 6 <= length <= 52:
                pattern = {index for index in range(length) if isqrt(24*index+1)**2 == 24*index+1}
                if size > len(pattern):
                    return True
                if size == len(pattern) and length in (8,13,16,23,27,36,41,52):
                    actual = {(item-subset[0])//stride for item in subset}
                    if actual != pattern and {length-1-item for item in actual} != pattern:
                        return True
    return False


def surviving(large, small):
    indices = sorted({hor*large+ver*small for hor in (-1,0,1) for ver in (-1,0,1)})
    assert len(indices) == 9
    return sum(not forbidden(mask) for mask in combinations(indices,7))


if __name__ == '__main__':
    excluded = []
    for large in range(3,26):
        for small in range(1,large):
            if gcd(large,small)==1 and not surviving(large,small):
                excluded.append((large,small))
    print('fully excluded shapes:',len(excluded),excluded)
    assert surviving(825,247) > 0
