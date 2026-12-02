from fractions import Fraction as Rat
from itertools import product
from math import isqrt


def square(value):
    return value >= 0 and isqrt(value.numerator)**2 == value.numerator and isqrt(value.denominator)**2 == value.denominator


def add(left,right,linear):
    if left is None or right is None:
        return right if left is None else left
    x,y = left
    u,v = right
    if x==u and y==-v:
        return None
    slope = (3*x*x+4*x+linear)/(2*y) if x==u else (y-v)/(x-u)
    new = slope*slope-2-x-u
    return new,slope*(x-new)-y


def multiples(point,bound,linear):
    values = [None]
    for _ in range(bound):
        values.append(add(values[-1],point,linear))
    return set(values) | {(x,-y) for item in values if item for x,y in [item]}


def run(bound):
    for cubic,first in ((6,-2),(3,-1),(10,-6),(8,0)):
        linear,constant = cubic*first-4,cubic*cubic+first*first-8
        primary = (Rat(2),Rat(cubic+first))
        secondary = (Rat(-2),Rat(cubic-first))
        multiple = add(primary,primary,linear)
        if (9*multiple[0]+6).denominator == 1:
            multiple = add(primary,multiple,linear)
        assert (9*multiple[0]+6).denominator != 1
        points = {add(left,right,linear) for left,right in product(multiples(primary,bound,linear),multiples(secondary,bound,linear))}
        xs = set()
        for point in points-{None}:
            abscissa,ordinate = point
            assert ordinate**2 == abscissa**3+2*abscissa**2+linear*abscissa+constant
            denom = cubic*cubic-4*abscissa-8
            if denom:
                xs.add((2*ordinate+cubic*abscissa+2*first)/denom)
            elif cubic*abscissa+2*first:
                xs.add((abscissa**2-4)/(2*cubic*abscissa+4*first))
        for value in xs:
            assert square(value**4+cubic*value**3+2*value**2+first*value+1)
        lifts = sorted(value for value in xs if square(1+value**2) and value!=0)
        print((cubic,first),'affine x:',len(xs),'nonzero lifts:',[str(value) for value in lifts],flush=True)


if __name__ == '__main__':
    run(12)
