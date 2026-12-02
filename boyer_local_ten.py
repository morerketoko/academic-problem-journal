from itertools import combinations
from math import gcd,isqrt
from sys import argv

from sympy import Poly,factorint,primerange,symbols


FORMS = ((97633,-286310,83521),(-40967,-113830,222121),(-96575,325410,277729),(-138071,192030,319225),(-179567,58650,360721))
MASKS = list(combinations(range(5),3))


def evaluate(form,num,den):
    top,mid,low = form
    return top*num*num+mid*num*den+low*den*den


def local_square(value,prime):
    if not value:
        return False
    valuation = 0
    while not value%prime:
        valuation += 1
        value //= prime
    return valuation%2==0 and (value%8==1 if prime==2 else pow(value,(prime-1)//2,prime)==1)


def local_audit():
    variable = symbols('t')
    polys = [Poly(evaluate(form,variable,1),variable) for form in FORMS]
    exceptional = set(primerange(2,257))
    for poly in polys:
        exceptional.update(factorint(abs(poly.LC()*poly.discriminant())))
    for first,second in combinations(polys,2):
        exceptional.update(factorint(abs(first.resultant(second))))
    attempts = 0
    obstructions = []
    for prime in sorted(map(int,exceptional)):
        pending = set(MASKS)
        for height in range(501):
            for num,den in ((height,1),(-height,1),(1,height),(1,-height)):
                if den==0:
                    continue
                good = [index for index,form in enumerate(FORMS) if local_square(evaluate(form,num,den),prime)]
                covered = pending.intersection(combinations(good,3))
                attempts += len(covered)
                pending -= covered
            if not pending:
                break
        def chart(mask,residue,modulus,inverse):
            num,den = (1,residue) if inverse else (residue,1)
            vals = [evaluate(FORMS[slot],num,den) for slot in mask]
            if all(local_square(val,prime) for val in vals):
                return True
            if any(val%modulus and not local_square(val,prime) for val in vals):
                return False
            assert modulus < prime**5 and prime>2
            return any(chart(mask,residue+digit*modulus,prime*modulus,inverse) for digit in range(prime))
        for mask in sorted(pending):
            if any(chart(mask,num,prime,False) for num in range(prime)) or chart(mask,0,prime,True):
                attempts += 1
            else:
                obstructions.append((prime,mask))
    print('exceptional/small primes:',len(exceptional),'locally soluble pairs:',attempts,'obstructions:',obstructions,flush=True)


def finite_search(bound):
    tables = []
    for prime in (11,17,23,29,31,37,41,43,47,59,61,67,71,73,79,83,89):
        squares = {val**2%prime for val in range(prime)}
        copies = ((1<<(prime*((2*bound+prime)//prime)))-1)//((1<<prime)-1)
        kinds = []
        for mask in MASKS:
            allowed = [num for num in range(prime) if all(evaluate(FORMS[index],num,1)%prime in squares for index in mask)]
            kinds.append([-1 if not den else copies*sum(1<<((num*den+bound)%prime) for num in allowed) for den in range(prime)])
        tables.append((prime,kinds))
    hits = set()
    tested = 0
    for den in range(1,bound+1):
        rows = [(den%prime,kinds) for prime,kinds in tables]
        for index,mask in enumerate(MASKS):
            bits = (1<<(2*bound+1))-1
            for residue,kinds in rows:
                bits &= kinds[index][residue]
                if not bits:
                    break
            while bits:
                bit = bits & -bits
                bits -= bit
                num = bit.bit_length()-1-bound
                if gcd(num,den)!=1:
                    continue
                tested += 1
                vals = [evaluate(FORMS[slot],num,den) for slot in mask]
                if all(val>=0 and isqrt(val)**2==val for val in vals):
                    hits.add((num,den,mask))
    assert (0,1,(0,2,3)) in hits
    print('height:',bound,'exact tests:',tested,'hits:',sorted(hits))


if __name__ == '__main__':
    local_audit()
    finite_search(int(argv[1]) if len(argv)>1 else 20000)
