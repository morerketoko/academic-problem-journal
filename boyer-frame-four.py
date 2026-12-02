from collections import Counter,deque
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
from runpy import run_path
from sys import argv

import numpy as np


base=run_path(str(Path(__file__).with_name('boyer-frame-orbit.py')))
grid=base['grid'];known=base['known']


def search(threshold,limit,budget=None):
    assert threshold in (4,5)
    ops=base['base'];indices=Counter(gcd(*(ops['dot'](p,ops['cross'](q,r)) for p,q,r in combinations(sub,3))) for sub in combinations(grid,threshold))
    assert set(indices)<={1,2,4}
    mats=base['matrices']();bound=int(np.abs(mats).max());queue=deque([(known,0)]);seen={known:0};layers=Counter();hits=set();repeated=set()
    while queue and sum(layers.values())<limit:
        seed,level=queue.popleft()
        if level!=seen[seed]:continue
        layers[level]+=1
        assert max(seed)*bound*18<2**51
        raw=mats@seed;vals=np.abs(raw)//np.gcd.reduce(raw,axis=1)[:,None];c,a,b=vals.T
        cells=np.stack([c+i*a+j*b for _,i,j in grid]);counts=np.zeros(len(vals),dtype=np.int8)
        for k in (1,2,-1,-2):
            test=k*cells;positive=np.maximum(test,0);roots=np.sqrt(positive).astype(np.int64)
            assert np.all(roots**2<=positive) and np.all((roots+1)**2>positive)
            counts=np.maximum(counts,(roots**2==test).sum(axis=0))
        for row,n in zip(vals[counts>=threshold],counts[counts>=threshold]):
            cc,aa,bb=map(int,row);pt=(cc,min(aa,bb),max(aa,bb));distinct=aa*bb and aa!=bb and aa!=2*bb and bb!=2*aa
            cost=1 if budget is None else int(n==4);dist=level+cost
            if budget is not None and dist>budget:continue
            if not distinct:repeated.add(pt)
            if n>=7 and distinct:hits.add(pt)
            if pt not in seen or dist<seen[pt]:
                seen[pt]=dist
                (queue.append if cost else queue.appendleft)((pt,dist))
    classes=Counter()
    for (cc,aa,bb),dist in seen.items():
        cells=[cc+i*aa+j*bb for _,i,j in grid]
        n=max(sum(k*v>=0 and isqrt(k*v)**2==k*v for v in cells) for k in (1,2,-1,-2));classes[dist,n]+=1
    print(threshold,len(seen),len(queue),sorted(layers.items()),len(repeated),sorted(hits),max(p[0] for p in seen),sorted(classes.items()),flush=True)


if __name__=='__main__':search(int(argv[1]),int(argv[2]),int(argv[3]) if len(argv)>3 else None)
