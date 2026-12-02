from itertools import combinations
from math import gcd, isqrt
from sys import argv

from boyer_stride import lower_squares


def search(edge):
    singles = lower_squares(edge)
    doubles = lower_squares(2*edge)
    centers = singles | {low+edge for low in singles | doubles}
    wins = set()

    def check(center, small):
        if small <= 0 or small == edge or small%24 or center%24 != 1 or gcd(center,small,edge) != 1:
            return
        large = small+edge
        count = 0
        for index,shift in enumerate((0,edge,-edge,small,-small,large,-large,large+small,-large-small)):
            cell = center+shift
            count += cell >= 0 and isqrt(cell)**2 == cell
            if count+8-index < 7:
                return
        wins.add((center,large,small))

    for center in centers:
        for low in singles:
            check(center,low-center)
            check(center,center-edge-low)
    for low,high in combinations(sorted(singles),2):
        center = (low+high+edge)//2
        check(center,high-center)
    for low in singles:
        center = low+edge
        if center not in singles:
            continue
        for root in range(1,isqrt(center)+1,2):
            opposite = 2*center-root**2
            if isqrt(opposite)**2 == opposite:
                check(center,(center-root**2-edge)//2)
    return wins


def audit():
    for edge in range(24,145,24):
        direct = set()
        for center in range(1,1800,24):
            for small in range(24,1800,24):
                large = small+edge
                cells = [center+hor*large+ver*small for hor in (-1,0,1) for ver in (-1,0,1)]
                if len(set(cells))==9 and gcd(center,large,small)==1 and sum(cell>=0 and isqrt(cell)**2==cell for cell in cells)>=7:
                    direct.add((center,large,small))
        assert direct == {hit for hit in search(edge) if hit[0]<1800 and hit[2]<1800}
    assert (180625,138600,41496) in search(97104)


if __name__ == '__main__':
    bound = int(argv[1]) if len(argv)>1 else 240000
    audit()
    winners = set()
    for edge in range(24,bound+1,24):
        winners.update(search(edge))
    print('max edge:',bound,'admissible edges:',bound//24,'primitive winners:',sorted(winners))
