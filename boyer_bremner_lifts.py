from functools import cache
from math import prod
from sys import argv

from sympy import divisors, isprime, primerange


def mul(left,right,ell):
    aa,bb=left
    cc,dd=right
    return (aa*cc-bb*dd)%ell,(aa*dd+bb*cc)%ell


def power(base,degree,ell):
    if degree<0:
        base=(base[0],-base[1]);degree=-degree
    result=(1,0)
    while degree:
        if degree%2: result=mul(result,base,ell)
        base=mul(base,base,ell);degree//=2
    return result


def offsets(ell,order):
    step=tuple(value*pow(289,-1,ell)%ell for value in (161,-240))
    twist=tuple(value*pow(25,-1,ell)%ell for value in (-7,-24))
    jump=power(step,1260,ell)
    if jump==(1,0): return None
    assert power(jump,order,ell)==(1,0)
    left=mul(twist,power(step,-1,ell),ell);right=mul(twist,twist,ell)
    uu=[];vv=[]
    for _ in range(order):
        uu.append(left[1]);vv.append(right[1]);left=mul(left,jump,ell);right=mul(right,jump,ell)
    return uu,vv


def lifts(order):
    moduli=sorted({ell for fac in divisors(2520*order) for ell in (fac-1,fac+1) if ell>2 and ell not in (5,17) and isprime(ell) and (ell-(1 if ell%4==1 else -1))==fac})
    candidates=None
    for ell in moduli:
        rows=offsets(ell,order)
        if rows is None:continue
        uu,vv=rows
        @cache
        def square(value):return value==0 or pow(value,(ell-1)//2,ell)==1
        if candidates is None:candidates=((aa,bb) for aa in range(order) for bb in range(order))
        candidates=[(aa,bb) for aa,bb in candidates if square((1+uu[aa]+vv[bb])%ell) and square((1+2*uu[aa]+vv[bb])%ell)]
        assert (0,0) in candidates
        if len(candidates)==1:return candidates
    return candidates if candidates is not None else [(aa,bb) for aa in range(order) for bb in range(order)]


if __name__=='__main__':
    unique=[int(order) for order in primerange(2,int(argv[1])+1) if len(lifts(int(order)))==1]
    print(unique,1260*prod(unique))
