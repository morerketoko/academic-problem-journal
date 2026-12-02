from collections import Counter
from itertools import product
from math import gcd, isqrt
from sys import argv

from sympy import I, Poly, QQ, symbols

from boyer_gaussian import mul
from boyer_search import parameters


def degree_audit(max_order):
    variable = symbols('t', real=True)
    base = Poly(1+variable**2,variable,domain=QQ)
    polys = {order: Poly(((1+I*variable)**(4*order)).expand().as_real_imag()[1],variable,domain=QQ)
             for order in range(1,max_order+1)}
    for top in range(2,max_order+1):
        genera = Counter()
        for lower in range(1,top):
            first = polys[top]
            second = polys[lower]*base**(2*(top-lower))
            for hor,ver,den in ((1,1,1),(1,1,2),(2,1,1),(1,2,1)):
                for left,right in product((-1,1),repeat=2):
                    poly = den*(den*base**(2*top)+left*hor*first+right*ver*second)
                    degree = sum(factor.degree() for factor,multiplicity in poly.sqf_list()[1] if multiplicity%2)
                    genera[(degree-1)//2] += 1
        assert min(genera)>=2
        print('order',top,'genera:',sorted(genera.items()))


def square(value):
    return value>=0 and isqrt(value)**2==value


def study(bound,max_order):
    hits = set()
    ratios = 0
    for major in range(2,bound+1):
        for minor in range(1+major%2,major,2):
            if gcd(major,minor)!=1:
                continue
            ratios += 1
            norm = major**2+minor**2
            step = mul((major,minor),(major,minor))
            step = mul(step,step)
            current,center,old = (1,0),1,[]
            for order in range(1,max_order+1):
                current = mul(current,step)
                center *= norm**2
                special = abs(current[1])
                old = [item*norm**2 for item in old]
                for other in old:
                    for first,second in parameters(special,other):
                        big,small = sorted((first,second),reverse=True)
                        if not small or big in (small,2*small):
                            continue
                        extra = [offset for offset in (big,small,big+small,big-small) if offset not in (special,other)]
                        if sum(square(center+sign*offset) for offset in extra for sign in (-1,1))>=2:
                            common = gcd(center,big,small)
                            hits.add((center//common,big//common,small//common))
                old.append(special)
    print('ratios:',ratios,'max order:',max_order,'primitive hits:',sorted(hits))


if __name__ == '__main__':
    bound,order = (map(int,argv[1:]) if len(argv)>1 else (150,6))
    degree_audit(order)
    study(bound,order)
