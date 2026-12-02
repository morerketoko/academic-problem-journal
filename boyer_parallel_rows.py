from math import gcd,isqrt
from sys import argv

from boyer_gap_shapes import scan


def square(value):
    return value>=0 and isqrt(value)**2==value


def rows(delta,first,second):
    hyp,scale=first
    other,multiple=second
    high=(hyp*multiple)**2
    low=(other*scale)**2
    center=2*(high+low)
    offset=2*abs(high-low)
    step=4*delta*(scale*multiple)**2
    if len({0,offset,step,offset+step,abs(offset-step)})!=5:return None
    if not any(square(value) for value in (center-step,center,center+step)):return None
    divisor=gcd(center,gcd(offset,step))
    return center//divisor,max(offset,step)//divisor,min(offset,step)//divisor


if __name__=='__main__':
    print(scan(int(argv[1]),rows,False))
