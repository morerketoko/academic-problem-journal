from itertools import combinations,permutations,product
from math import gcd,isqrt
from runpy import run_path
from sys import argv
import numpy as np


base=run_path('boyer-root-four.py');grid,area,relation=base['grid'],base['area'],base['relation']


def shapes(bound):
    return [(0,u,v,span) for span in range(3,bound+1) for u,v in combinations(range(1,span),2)
            if gcd(u,v,span)==1 and u<=span-v and (u,v,span)!=(1,3,4)]


def layouts():
    for pts in permutations(grid,4):
        if any(tuple((a*y,b*x) if flip else (a*x,b*y) for x,y in pts)<pts
               for a,b,flip in product((-1,1),(-1,1),(0,1))):continue
        inds=next(tri for tri in combinations(range(4),3) if area(*(pts[j] for j in tri)))
        a,b,c=(pts[j] for j in inds);det=area(a,b,c);weights=[]
        for pos in grid:
            s,t=area(a,pos,c),area(a,b,pos);weights.append((det*(det-s-t),det*s,det*t))
        yield pts,inds,relation(pts),weights


def search(bound):
    if not 4<=bound<=128:raise ValueError('outside audited int64 bounds')
    offsets=np.array(shapes(bound),dtype=np.int64);powers=offsets**2
    hits=set();tested=0;kept=0;cases=0
    for pts,inds,rel,weights in layouts():
        cases+=1;den=2*(offsets@rel);num=-(powers@rel);assert not np.any((den==0)&(num==0))
        valid=den!=0;tested+=int(valid.sum());anchors=(num[:,None]+den[:,None]*offsets[:,inds])**2
        counts=np.zeros(len(offsets),dtype=np.int8)
        for w,pos in zip(weights,grid):
            if pos in pts:continue
            values=anchors@w;nonneg=np.maximum(values,0);trial=np.rint(np.sqrt(nonneg)).astype(np.int64)
            assert np.all(((trial==0)|((trial-1)**2<nonneg)) & (nonneg<(trial+1)**2))
            counts+=(trial**2==values)
        for idx in np.flatnonzero(valid & (counts>=3)):
            vals=[sum(int(z)*h for z,h in zip(anchors[idx],w)) for w in weights]
            if len(set(vals))!=9:continue
            assert all(isqrt(vals[grid.index(p)])**2==vals[grid.index(p)] for p in pts)
            assert sum(v>=0 and isqrt(v)**2==v for v in vals)>=7
            common=gcd(*vals);assert isqrt(common)**2==common
            cen=vals[4];small,large=sorted((abs(vals[5]-cen),abs(vals[7]-cen)))
            hits.add((cen//common,small//common,large//common));kept+=1
    print(len(offsets),cases,tested,kept,sorted(hits),flush=True);return hits


if __name__=='__main__':search(int(argv[1]))
