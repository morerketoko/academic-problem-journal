from math import prod
from sys import argv

from sympy import divisors, isprime, primerange

from boyer_bremner_lifts import offsets


def line_lifts(order):
    primes=sorted({ell for fac in divisors(2520*order) for ell in (fac-1,fac+1) if ell>2 and ell not in (5,17) and isprime(ell) and ell-(1 if ell%4==1 else -1)==fac})
    live=[list(range(order)),list(range(order))]
    for ell in primes:
        rows=offsets(ell,order)
        if rows is None:continue
        uu,vv=rows
        for idx,sign in enumerate((1,-1)):
            keep=[]
            for residue in live[idx]:
                left,right=uu[sign*residue%order],vv[residue]
                if all(pow(val%ell,(ell-1)//2,ell)!=ell-1 for val in (1+left+right,1+2*left+right)):
                    keep.append(residue)
            live[idx]=keep
            assert 0 in keep
        if live==[[0],[0]]:break
    return live


if __name__=='__main__':
    primes=[int(order) for order in primerange(2,int(argv[1])+1) if line_lifts(int(order))==[[0],[0]]]
    modulus=1260*prod(primes)
    print(len(primes),len(str(modulus)),modulus>10**650)
