from itertools import product
from math import gcd, isqrt
from sys import argv

from boyer_gaussian import mul


LAYOUTS = ((1,(1,1),(1,-1)),(2,(1,1),(1,-1)),(1,(-1,1),(2,-1)),
           (1,(1,1),(2,1)),(1,(1,-1),(-1,2)),(1,(1,1),(1,2)))
MASKS = [(den,hor,ver,other,cross) for den,first,second in LAYOUTS
         for one,two in product((-1,1),repeat=2)
         for hor,ver,other,cross in [(one*first[0],one*first[1],two*second[0],two*second[1])]]
MODULI = (11,19,23,31,43,47,59,67,71,79,83,103,107,127,131,139,151,163)


def data(major,minor):
    norm = major**2+minor**2
    twice = mul((major,minor),(major,minor))
    fourth = mul(twice,twice)
    return norm**4,mul(fourth,fourth)[1],norm**2*fourth[1]


def values(triple,mask):
    center,first,second = triple
    den,hor,ver,other,cross = mask
    return den*(den*center+hor*first+ver*second),den*(den*center+other*first+cross*second)


def passes(triple,mask):
    return all(number>=0 and isqrt(number)**2==number for number in values(triple,mask))


def make_tables(bound,masks):
    tables = []
    for prime in MODULI:
        residues = {value**2%prime for value in range(prime)}
        copies = ((1<<(prime*((bound+prime)//prime)))-1)//((1<<prime)-1)
        line = [data(value,1) for value in range(prime)]
        kinds = []
        for mask in masks:
            allowed = [pos for pos,triple in enumerate(line) if all(num%prime in residues for num in values(triple,mask))]
            kinds.append([copies*sum(1<<(pos*scale%prime) for pos in allowed) if scale else -1 for scale in range(prime)])
        tables.append((prime,kinds))
    return tables


def search(bound,masks=MASKS):
    tables = make_tables(bound,masks)
    tested = 0
    hits = set()
    for minor in range(1,bound):
        available = ((1<<(bound+1))-(1<<(minor+1))) & (((1<<(2*((bound+2)//2)))-1)//3 << (1-minor%2))
        local = [(kinds,minor%prime) for prime,kinds in tables]
        for index,mask in enumerate(masks):
            bits = available
            for kinds,residue in local:
                bits &= kinds[index][residue]
                if not bits:
                    break
            while bits:
                bit = bits & -bits
                bits -= bit
                major = bit.bit_length()-1
                if gcd(major,minor)!=1:
                    continue
                tested += 1
                if passes(data(major,minor),mask):
                    hits.add((major,minor,index))
    return tested,hits


if __name__ == '__main__':
    limit = int(argv[1]) if len(argv)>1 else 10000
    tiny = {(major,minor,index) for major in range(2,41) for minor in range(1,major)
            if (major-minor)%2 and gcd(major,minor)==1 for index,mask in enumerate(MASKS) if passes(data(major,minor),mask)}
    assert search(40)[1]==tiny
    controls = sorted({(den,hor,ver,hor,ver) for den,hor,ver,_,_ in MASKS})
    control_hits = search(40,controls)[1]
    control_direct = {(major,minor,index) for major in range(2,41) for minor in range(1,major)
                      if (major-minor)%2 and gcd(major,minor)==1 for index,mask in enumerate(controls) if passes(data(major,minor),mask)}
    assert control_hits==control_direct and {(2,1),(4,1)} <= {item[:2] for item in control_hits}
    count,found = search(limit)
    print('height:',limit,'exact mask tests:',count,'joint hits:',sorted(found))
