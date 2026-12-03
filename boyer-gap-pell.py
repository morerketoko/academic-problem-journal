from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt
from runpy import run_path
from functools import lru_cache


UNITS = {28:(7,8,3), 40:(10,19,6), 56:(14,15,4), 66:(66,65,8),
         78:(78,53,6), 296:(74,3699,430), 716:(179,4190210,313191)}


@lru_cache(None)
def orbit_data(form):
    a,b,c = form
    field,unit,step = UNITS[a]
    assert unit*unit-field*step*step == 1 and isqrt(a//field)**2*field == a
    norm = (b//2)**2-a*c
    bound = isqrt(abs(norm)*(unit+1)//2)+1
    radical = Decimal(field).sqrt()
    epsilon = unit+step*radical
    seeds = []
    for y in range(-bound//isqrt(field)-1,bound//isqrt(field)+2):
        square = norm+field*y*y
        if square<0 or isqrt(square)**2!=square: continue
        for x in {isqrt(square),-isqrt(square)}:
            if abs(x)>bound or (x<=0 and y<=0): continue
            alpha = x+y*radical
            if alpha<=0: continue
            assert Decimal('1e-10') < alpha < Decimal('1e10')
            seeds.append((x,y,alpha))
    return field,unit,step,epsilon,seeds


def reduce_pair(first,second):
    a,b,c = first
    other,_,_ = second
    field,unit,step,eps,seeds = orbit_data(first)
    _,_,_,eta,others = orbit_data(second)
    theta = eps.ln()/eta.ln()
    denom = Fraction(theta).limit_denominator(10**48).denominator
    error = abs(denom*theta-(denom*theta).to_integral_value())
    assert denom<10**49 and error<Decimal('1e-40')
    for _,_,alpha in seeds:
        for _,_,beta in others:
            shift = (other*alpha/(a*beta)).ln()/eta.ln()
            distance = abs(denom*shift-(denom*shift).to_integral_value())
            assert distance > Decimal('0.00001') + 10**30*error
    hits = set()
    for x,y,_ in seeds:
        for exponent in range(300):
            if (x-b//2)%a==0:
                param=(x-b//2)//a
                val=second[0]*param**2+second[1]*param+second[2]
                if param>53 and val>=0 and isqrt(val)**2==val: hits.add(param)
            x,y=unit*x+field*step*y,step*x+unit*y
    return len(seeds)*len(others),sorted(hits)


def main():
    rows=run_path('boyer-gap-lift.py')['exact']()
    sieve=run_path('boyer-gap-reciprocity.py')['sieve']
    pairs=set()
    count=0
    for weight,forms in rows:
        if any(a in (3,10) for a,b,c in forms) or not sieve(forms): continue
        count+=1
        desired = (296,716) if any(a==296 for a,b,c in forms) else {1:(28,40),5:(56,78),7:(40,66)}[weight]
        pairs.add(tuple(next(form for form in forms if form[0]==a) for a in desired))
    assert (count,len(pairs))==(12,9)
    for first,second in sorted(pairs):
        result=reduce_pair(first,second)
        assert not result[1]
        print(first,second,result,flush=True)


if __name__=='__main__':
    with localcontext() as context:
        context.prec=140
        main()
