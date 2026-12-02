from fractions import Fraction
from itertools import combinations
from math import isqrt, prod
from sys import argv

from boyer_two_pairs import LAYOUTS


def prime(value):
    return value >= 2 and all(value % div for div in range(2, isqrt(value)+1))


def local_counts(order):
    ell = 4*order-1
    inv = pow(625,-1,ell)
    real, imag = -527*inv % ell, -336*inv % ell
    if (real,imag) == (1,0):
        return None
    offsets = []
    aa, bb = 1, 0
    for _ in range(order):
        offsets.append(bb)
        aa, bb = (aa*real-bb*imag)%ell, (aa*imag+bb*real)%ell
    assert (aa,bb)==(1,0) and len(set(offsets))==order
    squares = {root*root%ell for root in range(ell)}
    rows = []
    for group in LAYOUTS:
        forms = [(aa*sgn,bb*sgn,pow(den,-1,ell)) for aa,bb,den in group for sgn in [-1,1]]
        masks = [[sum(1<<idx for idx,right in enumerate(offsets) if (1+invden*(ca*left+cb*right))%ell in squares) for ca,cb,invden in forms] for left in offsets]
        rows.extend(sum((row[one]&row[two]).bit_count() for row in masks) for one,two in combinations(range(4),2))
    return rows


def density(limit):
    bounds = [Fraction(1)]*36
    orders = []
    for order in range(3,limit+1,2):
        if not prime(order) or not prime(4*order-1):
            continue
        counts=local_counts(order)
        if counts is not None:
            orders.append(order)
            bounds=[old*Fraction(count,order*order) for old,count in zip(bounds,counts)]
    return orders, sum(bounds), 2*prod(orders)


if __name__=='__main__':
    orders, upper, period = density(int(argv[1]))
    print(len(orders),orders,'period',period,'upper (display only)',float(upper))
    if len(argv)>2:
        print('strict inequality verified:',upper < Fraction(argv[2]))
