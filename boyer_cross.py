from itertools import combinations_with_replacement
from math import gcd, isqrt
from sys import argv


def anchors(limit):
    result = []
    for major in range(2,limit+1):
        for minor in range(1+major%2,major,2):
            if gcd(major,minor) != 1:
                continue
            step = 4*major*minor*(major**2-minor**2)
            middle = (major**2+minor**2)**2
            for position in (-1,0,1):
                root_sq = middle+position*step
                assert isqrt(root_sq)**2 == root_sq
                result.append((root_sq,step,position))
    return result


def study(limit):
    hits = set()
    checked = 0
    for (left,first,pos),(right,second,other) in combinations_with_replacement(anchors(limit),2):
        origin = left*right
        hor, ver = first*right, second*left
        if hor == ver or hor == 2*ver or ver == 2*hor:
            continue
        center = origin-pos*hor-other*ver
        checked += 1
        squares = 0
        for row in (-1,0,1):
            if row == pos:
                continue
            for col in (-1,0,1):
                if col != other:
                    cell = center+row*hor+col*ver
                    squares += cell >= 0 and isqrt(cell)**2 == cell
        if squares >= 2:
            common = gcd(center,hor,ver)
            large, small = sorted((hor//common,ver//common),reverse=True)
            hits.add((center//common,large,small))
    print('parameter bound:',limit,'crosses:',checked,'hits:',sorted(hits))
    if limit >= 40:
        assert (180625,138600,41496) in hits


if __name__ == '__main__':
    study(int(argv[1]) if len(argv)>1 else 40)
