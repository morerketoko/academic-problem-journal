from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt
from sys import argv

from sympy import factorint


def audit(bound):
    pairs = defaultdict(set)
    for real in range(2, isqrt(bound)+1):
        for imag in range(1, min(real-1, isqrt(bound-real*real))+1):
            center = real*real+imag*imag
            if center%2:
                pairs[center].add(2*real*imag)
    counts = Counter()
    examples = {}
    for center, offsets in pairs.items():
        for triple in combinations(sorted(offsets), 3):
            if gcd(center, *triple)!=1:
                continue
            for weights in ((1,1,1),(2,1,1),(1,2,1),(1,1,2)):
                if not any(sum(val*weight*sign for val,weight,sign in zip(triple,weights,(1,*signs)))==0 for signs in product((-1,1),repeat=2)):
                    continue
                counts['triples']+=1
                for prime, exponent in factorint(center).items():
                    assert prime%4==1
                    power = prime**exponent
                    other = center//power
                    levels = [power//gcd(power,val) for val in triple]
                    top = [idx for idx,level in enumerate(levels) if level==power]
                    assert len(top)>=2
                    low = min(levels)
                    assert low < sum(weights)*other
                    if len(top)==3:
                        counts['all']+=1
                    elif weights[top[0]]==weights[top[1]]:
                        assert power//low < other
                        counts['equal']+=1
                        examples.setdefault('equal',(center,triple,weights,prime))
                    else:
                        assert prime%8==1
                        counts['unequal']+=1
                        examples.setdefault('unequal',(center,triple,weights,prime))
    return dict(counts),examples


if __name__=='__main__':
    print(audit(int(argv[1]) if len(argv)>1 else 250000))
