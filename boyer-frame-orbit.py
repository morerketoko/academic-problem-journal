from collections import deque,Counter
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
from runpy import run_path
from sys import argv

import numpy as np


base=run_path(str(Path(__file__).with_name('boyer-projective-transport.py')))
grid=base['GRID'];known=(180625,41496,138600)


def matrices():
    def orient(col):return col if next(v for v in col if v)>0 else tuple(-v for v in col)
    reps=set()
    for mat in base['frame_maps']()[1]:
        center=orient(mat[::3]);sides=sorted(orient(mat[k::3]) for k in (1,2))
        reps.add((center,*sides))
    assert len(reps)==15711
    return np.array(sorted(reps),dtype=np.int64)


def neighbors(mats,seed,threshold):
    assert max(seed)*int(np.abs(mats).max())*18<2**51
    raw=mats@seed;vals=np.abs(raw)//np.gcd.reduce(raw,axis=1)[:,None];c,a,b=vals.T
    ok=(a!=0)&(b!=0)&(a!=b)&(a!=2*b)&(b!=2*a);vals=vals[ok];c,a,b=vals.T
    cells=np.array([c+i*a+j*b for _,i,j in grid]);counts=np.zeros(len(vals),dtype=int)
    for k in (1,2):
        test=k*cells;floors=np.sqrt(np.maximum(test,0)).astype(np.int64)
        assert np.all(floors*floors<=np.maximum(test,0)) and np.all((floors+1)**2>np.maximum(test,0))
        counts=np.maximum(counts,(floors*floors==test).sum(axis=0))
    return {(int(c),min(int(a),int(b)),max(int(a),int(b))):int(n) for (c,a,b),n in zip(vals[counts>=threshold],counts[counts>=threshold])}


def scalar_neighbors(maps,seed,threshold):
    out={};xx,yy,zz=seed
    for h,i,j,k,l,m,n,o,p in maps:
        c=abs(h*xx+k*yy+n*zz);a=abs(i*xx+l*yy+o*zz);b=abs(j*xx+m*yy+p*zz)
        if not a*b or a==b or a==2*b or b==2*a:continue
        d=gcd(c,a,b);c//=d;a//=d;b//=d
        squares=doubles=0
        for idx,val in enumerate((c,c+a,c-a,c+b,c-b,c+a+b,c-a-b,c+a-b,c-a+b)):
            if val>=0:
                squares+=isqrt(val)**2==val;doubles+=isqrt(2*val)**2==2*val
            if max(squares,doubles)+8-idx<threshold:break
        if max(squares,doubles)>=threshold:out[c,min(a,b),max(a,b)]=max(squares,doubles)
    return out


def sweep(threshold,limit,verify=False):
    assert threshold in (5,6)
    indices=[gcd(*(base['dot'](p,base['cross'](q,r)) for p,q,r in combinations(group,3))) for group in combinations(grid,threshold)]
    assert set(indices)=={1,2}
    mats=matrices();full=base['frame_maps']()[1] if verify else ();queue=deque([(known,0)]);seen={known};depth=Counter();hits=set();steps=0
    while queue and steps<limit:
        seed,level=queue.popleft();depth[level]+=1;steps+=1
        adjacent=neighbors(mats,seed,threshold)
        if verify:assert adjacent==scalar_neighbors(full,seed,threshold)
        for pt,n in adjacent.items():
            if n>=7:hits.add(pt)
            if pt not in seen:seen.add(pt);queue.append((pt,level+1))
    print(steps,len(queue),sorted(depth.items()),sorted(hits),max(p[0] for p in seen))


if __name__=='__main__':sweep(int(argv[1]),int(argv[2]),'--verify' in argv[3:])
