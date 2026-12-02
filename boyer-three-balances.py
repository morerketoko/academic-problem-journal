from collections import Counter
from itertools import combinations
from math import isqrt


ROOTS=(23,205,289,373,425,527,565)
SLOTS=((-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(1,-1),(1,0))


def pairings(items):
    if not items:
        yield ();return
    for pos in range(1,len(items)):
        for tail in pairings(items[1:pos]+items[pos+1:]):
            yield ((items[0],items[pos]),)+tail


def certify(pairs,prime):
    inv=[pow(root*root,-1,prime) for root in ROOTS]
    for da,db in [(1,t) for t in range(prime)]+[(0,1)]:
        form=[(da*i+db*j)*v%prime for (i,j),v in zip(SLOTS,inv)]
        diff=[(form[i]-form[j])**2 for i,j in pairs];mean=[form[i]+form[j] for i,j in pairs]
        if ((diff[0]-diff[1])*(mean[0]-mean[2])-(diff[0]-diff[2])*(mean[0]-mean[1]))%prime==0:return False
    return True


if __name__=='__main__':
    primes=[p for p in range(3,1000,2) if all(p%d for d in range(2,isqrt(p)+1)) and all(q%p for q in ROOTS)]
    counts=Counter(next(p for p in primes if certify(pairs,p)) for six in combinations(range(7),6) for pairs in pairings(six))
    print(sum(counts.values()),sorted(counts.items()))
