from fractions import Fraction as Rat
from itertools import combinations,permutations,product
from math import gcd,isqrt,lcm

from sympy import Poly,symbols


def square(value):
    return value>=0 and isqrt(value.numerator)**2==value.numerator and isqrt(value.denominator)**2==value.denominator


def plus(point,other,second,linear):
    if point is None or other is None:
        return other if point is None else point
    x,y = point
    u,v = other
    if x==u and y==-v:
        return None
    slope = (3*x*x+2*second*x+linear)/(2*y) if x==u else (y-v)/(x-u)
    new = slope**2-second-x-u
    return new,slope*(x-new)-y


def run(limit=14):
    variable = symbols('t')
    center = (425+23*variable)**2
    big = center-(205-373*variable)**2
    small = center-(373+205*variable)**2
    polys = [Poly(center+hor*big+ver*small,variable) for hor,ver in product((-1,0,1),repeat=2)]
    assert polys[0] == Poly((23-425*variable)**2,variable)
    for first,second,third in combinations((2,5,6,7,8),3):
        sextic = polys[first]*polys[second]*polys[third]
        assert sextic.degree()==6 and sextic.gcd(sextic.diff()).degree()==0
    parameters = {Rat(0)}
    infinite = models = 0
    for first,next_cell in permutations((2,6,7),2):
        quadr,linear,constant = map(int,polys[first].all_coeffs())
        high,middle,low = map(int,polys[next_cell].all_coeffs())
        start = isqrt(constant)
        num,den = linear-2*start*variable,variable**2-quadr
        quartic = Poly((low*den**2+middle*num*den+high*num**2)/low,variable)
        if quartic.discriminant()==0:
            continue
        models += 1
        _,bc,cc,dd,ee = map(Rat,quartic.all_coeffs())
        lin,cons = bc*dd-4*ee,dd**2+ee*(bc**2-4*cc)
        x = Rat(linear,2*start)
        lists = []
        for sign in (-1,1):
            y = sign*(x**2-quadr)
            initial = 2*(y+x*x)+bc*x
            seed = initial,((bc**2-4*initial-4*cc)*x-bc*initial-2*dd)/2
            assert seed[1]**2==initial**3+cc*initial**2+lin*initial+cons
            point = None
            part = {None}
            for index in range(1,limit+1):
                point = plus(point,seed,cc,lin)
                if point is None:
                    break
                if index==12:
                    infinite += 1
                if index<=6:
                    part.update((point,(point[0],-point[1])))
                abscissa,ordinate = point
                divisor = bc**2-4*abscissa-4*cc
                if not divisor:
                    continue
                slope = (2*ordinate+bc*abscissa+2*dd)/divisor
                if slope**2==quadr:
                    continue
                param = (linear-2*start*slope)/(slope**2-quadr)
                parameters.add(param)
            lists.append(part)
        for left,right in product(*lists):
            point = plus(left,right,cc,lin)
            if point is None:
                continue
            abscissa,ordinate = point
            divisor = bc**2-4*abscissa-4*cc
            if divisor:
                slope = (2*ordinate+bc*abscissa+2*dd)/divisor
                if slope**2!=quadr:
                    parameters.add((linear-2*start*slope)/(slope**2-quadr))
    winners = set()
    six = 0
    witness = None
    for param in parameters:
        vals = [sum(Rat(val)*param**order for (order,),val in poly.terms()) for poly in polys]
        if len(set(vals))<9:
            continue
        count = sum(map(square,vals))
        assert count>=6
        six += count==6
        if count==6 and (witness is None or max(abs(param.numerator),param.denominator)<max(abs(witness.numerator),witness.denominator)):
            witness = param
        if count>=7:
            raw = [vals[4],abs(vals[4]-vals[1]),abs(vals[4]-vals[3])]
            scale = lcm(*(item.denominator for item in raw))
            ints = [int(item*scale) for item in raw]
            common = gcd(*ints)
            winners.add((ints[0]//common,*sorted((ints[1]//common,ints[2]//common),reverse=True)))
    print('smooth models:',models,'infinite-order seed certificates:',infinite,'distinct t:',len(parameters),'six-square parameters:',six,'seven-square classes:',sorted(winners))
    print('lowest-height six-square parameter:',witness)


if __name__ == '__main__':
    run()
