from functools import cache
from math import isqrt
from sys import argv

from sympy import divisors, isprime, primerange

from boyer_bremner_lifts import mul, power


@cache
def generator(prime,ell):
    aa=next(idx for idx in range(1,isqrt(prime)+1) if isqrt(prime-idx*idx)**2==prime-idx*idx)
    bb=isqrt(prime-aa*aa)
    return tuple(val*pow(prime,-2,ell)%ell for val in power((aa,bb),4,ell))


def step_filter(prime,gap,ell,start,stride,indices):
    gen=generator(prime,ell); jump=power(gen,stride,ell); high=power(gen,start,ell); low=power(gen,start-gap,ell);prev=0;out=[]
    @cache
    def square(value):return value==0 or pow(value,(ell-1)//2,ell)==1
    for idx,mask in indices:
        dist=idx-prev
        if dist:
            scale=jump if dist==1 else power(jump,dist,ell)
            high=mul(high,scale,ell);low=mul(low,scale,ell);prev=idx
        aa,bb=high[1],low[1];plus=aa+bb;minus=aa-bb;half=(ell+1)//2
        pairs=((plus,minus),(plus*half,minus*half),(plus,aa+plus),(minus,aa+minus),(plus,bb+plus),(-minus,bb-minus))
        keep=0
        for pos,(left,right) in enumerate(pairs):
            part=(mask>>(4*pos))&15
            if not part:continue
            if not square((1+left)%ell):part&=10
            if not square((1-left)%ell):part&=5
            if not square((1+right)%ell):part&=12
            if not square((1-right)%ell):part&=3
            keep|=part<<(4*pos)
        if keep:out.append((idx,keep))
    return out


def base(prime,gap):
    states=[(idx,0xffffff) for idx in range(1260)]
    for ell in primerange(3,1200):
        if ell!=prime and power(generator(prime,ell),1260,ell)==(1,0):states=step_filter(prime,gap,ell,0,1,states)
    return states


def lift(prime,gap,residue,mask,order):
    states=[(idx,mask) for idx in range(order) if (residue+1260*idx)*(residue+1260*idx-gap)*(2*(residue+1260*idx)-gap)%order]
    if not states:return True
    for fac in divisors(2520*order):
        for ell in (fac-1,fac+1):
            if ell<=2 or ell==prime or not isprime(ell) or ell-(1 if ell%4==1 else -1)!=fac:continue
            jump=power(generator(prime,ell),1260,ell)
            if jump==(1,0):continue
            assert power(jump,order,ell)==(1,0)
            states=step_filter(prime,gap,ell,residue,1260,states)
            if not states:return True
    return False


def upper_index(prime,gap):
    scale=3*prime**gap
    delta=144*scale**12
    c1=11*(1+isqrt(delta))*(8+delta.bit_length())**4
    c2=10000*max(400*scale**8,256*delta)
    return gap+7*10**124*2**55*prime**24*prime.bit_length()**6*c1*c1.bit_length()**2*(21*c1+2+c2.bit_length())


def certify(prime,gap,limit):
    assert isprime(prime) and prime%4==1 and gap>0
    threshold=2*upper_index(prime,gap)**3
    states=base(prime,gap);print('p,d,threshold bits,classes:',prime,gap,threshold.bit_length(),len(states),flush=True)
    for residue,mask in states:
        modulus=1;used=0
        for order in primerange(11,limit+1):
            if lift(prime,gap,residue,mask,order):modulus*=order;used+=1
            if modulus>threshold:break
        print(residue,used,modulus.bit_length(),modulus>threshold,flush=True)
        if modulus<=threshold:return False
    return True


def selftest():
    rows=(((1,1,1),(1,-1,1)),((1,1,2),(1,-1,2)),((1,1,1),(2,1,1)),((1,-1,1),(2,-1,1)),((1,1,1),(1,2,1)),((-1,1,1),(-1,2,1)))
    checks=0
    for prime,imag in [(5,2),(17,4)]:
        numerators=[0];real,other=1,0
        for _ in range(80):
            for _ in range(4):real,other=real-imag*other,imag*real+other
            numerators.append(other)
        for ell in (11,19,43):
            squares={value*value%ell for value in range(ell)}
            for gap in (1,2,3):
                actual=dict(step_filter(prime,gap,ell,gap+1,3,[(idx,0xffffff) for idx in range(25)]))
                for idx in range(25):
                    high=gap+1+3*idx;center=prime**(2*high)
                    first=numerators[high];second=prime**(2*gap)*numerators[high-gap];mask=0
                    for layout,pair in enumerate(rows):
                        for signs in range(4):
                            cells=[center+(aa*first+bb*second)//den*(-1 if signs&(1<<slot) else 1) for slot,(aa,bb,den) in enumerate(pair)]
                            if all(value%ell in squares for value in cells):mask|=1<<(4*layout+signs)
                    assert mask==actual.get(idx,0);checks+=1
    return checks


if __name__=='__main__':
    if argv[1:]==['--self-test']: print('exact masks checked:',selftest())
    else: print('excluded:',certify(*map(int,argv[1:])))
