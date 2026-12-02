from functools import cache
from itertools import combinations
from math import gcd, isqrt
from sys import argv

from sympy import factorint

from boyer_common_factor import directions
from boyer_gaussian import mul, square
from boyer_search import parameters
from boyer_thin_finite import represent


def conj(value):
    return value[0], -value[1]


def norm(value):
    return sum(x*x for x in value)


@cache
def divisors_of_square(norm_s):
    divisors = [(1,0)]
    for prime, exp in factorint(norm_s).items():
        if prime%4!=1 or exp<2:
            continue
        base = represent(int(prime))
        powers = [(1,0)]
        val = (1,0)
        for _ in range(exp//2):
            val = mul(val,base)
            powers.extend((val,conj(val)))
        divisors = [mul(a,b) for a in divisors for b in powers]
    return divisors[1:]


def inverse_ray(value):
    radius = isqrt(norm(value))
    if radius**2!=norm(value) or not radius:
        return None
    if value[1]==0:
        return (1,0)
    re, im = radius+value[0], -value[1]
    factor = gcd(re,im)
    return re//factor, im//factor


def scan(bound):
    if not 1<=bound<=10**6:
        raise ValueError('all-unit input only verified to 10^6')
    counts = [0]*5
    six, seven = set(),set()
    for n, rows in directions(bound).items():
        if len(rows)<2 or any(p%4!=1 for p in factorint(n)):
            continue
        for first,second in combinations(rows,2):
            for a,b in ((1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1)):
                s = (a*first[0]+b*second[0],a*first[1]+b*second[1])
                if s==(0,0):
                    raise ArithmeticError('equal unit directions')
                for nu in divisors_of_square(norm(s)):
                    j = norm(nu)
                    nu2 = mul(nu,nu)
                    lead = mul(nu2,s)
                    if gcd(j,n)!=1 or any(v%(j*j) for v in lead):
                        continue
                    counts[0] += 1
                    for third in rows:
                        tail = mul(conj(nu2),third)
                        for c in ((1,-1,2,-2) if abs(a)==abs(b)==1 else (1,-1)):
                            counts[1] += 1
                            beta = inverse_ray((lead[0]+c*tail[0],lead[1]+c*tail[1]))
                            if beta is None or any(v%j for v in mul(beta,conj(nu))):
                                continue
                            lam = mul(nu,beta)
                            m = norm(lam)
                            if gcd(*lam)!=1 or gcd(m,n)!=1:
                                continue
                            counts[2] += 1
                            center = m*n
                            if center%24!=1 or square(center):
                                continue
                            counts[3] += 1
                            lm2 = mul(lam,lam)
                            mix = mul(beta,conj(nu))
                            offsets = [mul(lm2,first)[1],mul(lm2,second)[1],mul(mul(mix,mix),third)[1]]
                            if a*offsets[0]+b*offsets[1]+c*offsets[2]!=0 or m>36*n**3:
                                raise ArithmeticError('inverse check')
                            ds = set(map(abs,offsets))
                            if 0 in ds or len(ds)!=3:
                                continue
                            for major,minor in parameters(abs(offsets[0]),abs(offsets[1])):
                                slots = {major,minor,major+minor,abs(major-minor)}
                                if len(slots-{0})!=4 or not ds<=slots or gcd(center,gcd(major,minor))!=1:
                                    continue
                                shape = center,max(major,minor),min(major,minor)
                                assert all(square(center+d) and square(center-d) for d in ds)
                                counts[4] += 1
                                six.add(shape)
                                rest, = slots-ds
                                if square(center+rest) or square(center-rest):
                                    seven.add(shape)
    return counts,sorted(six),sorted(seven)


if __name__=='__main__':
    print(scan(int(argv[1])))
