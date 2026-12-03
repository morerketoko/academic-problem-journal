from collections import Counter
from itertools import combinations,product
from math import isqrt
from pathlib import Path
from runpy import run_path


old=run_path(str(Path(__file__).with_name('boyer-gap-branches.py')))
residual={tuple((a,c) for a,b,c in fs if b==0) for fs in old['sieve']()}
assert residual=={((90,10),(198,-2)),((80,20),(208,-12)),((20,80),(52,-48)),((2,-1),(30,19)),((10,90),(22,-18))}
grid=tuple(product((-1,0,1),repeat=2));remaining=Counter()
for u,v in combinations(grid,2):
    dx,dy=v[0]-u[0],v[1]-u[1]
    for extra in combinations(sorted(set(grid)-{u,v}),5):
        slopes=[dy*(i-u[0])-dx*(j-u[1]) for i,j in extra];nonzero=list(filter(None,slopes))
        if len(nonzero)==len(set(nonzero)):remaining[tuple(sorted((abs(dx),abs(dy)))),slopes.count(0)]+=1
assert remaining=={((1,1),1):16,((2,2),1):8,((1,2),0):88}
primes=set()
for h,k in product((1,2,3,6),(-24,12,48)):
    z=6//h;b=k-12;disc=b*b-144
    for div in old['divisors'](abs(disc)):
        for s in (div,-div):
            num=s+disc//s-2*b
            if num%(4*z*z):continue
            p=num//(4*z*z);val=(z*p-h)**2+k*p
            if p>3 and val>=0 and isqrt(val)**2==val and all(p%j for j in range(2,isqrt(p)+1)):primes.add(p)
assert primes=={5}
coverage=[min(sum((i+dx,j+dy) in group for i,j in group) for group in combinations(grid,7)) for dx,dy in ((1,0),(0,1),(1,1),(1,-1))]
assert coverage==[2,2,1,1]
print(remaining,primes,coverage)
