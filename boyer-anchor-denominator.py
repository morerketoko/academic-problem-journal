from itertools import combinations, product
from math import gcd, isqrt
from sys import argv
from sympy import factorint, divisors


def exact_square(value):
    return value >= 0 and isqrt(value)**2 == value


def gaussian(left,right):
    a,b = left
    c,d = right
    return a*c-b*d,a*d+b*c


def double_square_parts(radius):
    options = [(1,1)]
    for prime,exp in factorint(radius).items():
        if prime%4 != 1:
            options = [(a*prime**exp,b*prime**exp) for a,b in options]
            continue
        a = next(a for a in range(1,isqrt(prime)+1) if exact_square(prime-a*a))
        b = isqrt(prime-a*a)
        powers = [(1,0)]
        for _ in range(2*exp):
            powers.append(gaussian(powers[-1],(a,b)))
        parts = [gaussian(powers[j],(real,-imag)) for j,(real,imag) in enumerate(reversed(powers))]
        options = [gaussian(first,second) for first,second in product(options,parts)]
    return {coord**2 for point in options for coord in point}


def inspect_line(low,step,kind,bound):
    forms = [(low+step*a,b-(a if kind==2 else kind)) for a,b in product(range(3),repeat=2)]
    off = [(base,slope) for base,slope in forms if slope]
    pairs = [(min(first,last),abs(first-last),slope) for (first,slope),(last,other) in combinations(off,2) if slope==other]
    hits = set()
    tested = 0
    for rootden in range(1,bound+1):
        den = rootden**2
        nums = set()
        for diff in {pair[1] for pair in pairs}:
            target = diff*den
            for small in divisors(target,generator=True):
                large = target//small
                if small>large or (large-small)%2:
                    continue
                square = ((large-small)//2)**2
                for base,gap,slope in pairs:
                    if gap==diff and (square-base*den)%slope==0:
                        nums.add((square-base*den)//slope)
        if kind==2:
            for square in double_square_parts(isqrt(low+step)*rootden):
                if (square-low*den)%2==0:
                    nums.add((square-low*den)//2)
        for num in nums:
            if gcd(num,rootden)!=1:
                continue
            tested += 1
            if sum(exact_square(base*den+slope*num) for base,slope in off)<4:
                continue
            if len({base*den+slope*num for base,slope in forms})==9:
                hits.add((num,den))
    return tested,sorted(hits)


if __name__=='__main__':
    for radius in range(1,80):
        assert double_square_parts(radius)=={n*n for n in range(isqrt(2*radius**2)+1) if exact_square(2*radius**2-n*n)}
    assert (138600,1) in inspect_line(529,41496,0,1)[1]
    for step,kind in product((24,840),range(3)):
        print(step,kind,inspect_line(1,step,kind,int(argv[1])),flush=True)
