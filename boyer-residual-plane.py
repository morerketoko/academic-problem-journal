from itertools import combinations, product
from math import gcd, isqrt
from sys import argv

import numpy as np


SLOTS=((-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(1,-1),(1,0))
KNOWN=(23,205,289,373,425,527,565)
SIGNS=np.array([(1,*tail) for tail in product((1,-1),repeat=6)],dtype=np.int64)


def equations(values):
    return np.stack([values[...,idx]-values[...,0]-(row+1)*(values[...,3]-values[...,0])-(col+1)*(values[...,1]-values[...,0]) for idx in (2,4,5,6) for row,col in [SLOTS[idx]]],axis=-1)


def seeds(bound):
    result={(1,)*7}
    for a,b in ((1,0),(0,1),(1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1)):
        levels=[a*i+b*j for i,j in SLOTS];lo=min(levels);hi=max(levels);span=hi-lo
        for small,large in combinations(range(bound+1),2):
            if gcd(small,large)>span:continue
            for left,right in ((small**2,large**2),(large**2,small**2)):
                roots=[]
                for level in levels:
                    value,rem=divmod((hi-level)*left+(level-lo)*right,span);root=isqrt(value)
                    if rem or root**2!=value:break
                    roots.append(root)
                else:
                    if gcd(*roots)==1:result.add(tuple(roots))
    return sorted(result)


def planes(anchor,third):
    other=equations(anchor*third);ranklow=nonzero=0;hits=set()
    for known in SIGNS*np.array(KNOWN):
        first=equations(anchor*known);last=equations(known*third)
        keep=np.ones(len(third),dtype=bool)
        for i,j,k in combinations(range(4),3):
            det=first[i]*(other[:,j]*last[:,k]-other[:,k]*last[:,j])-first[j]*(other[:,i]*last[:,k]-other[:,k]*last[:,i])+first[k]*(other[:,i]*last[:,j]-other[:,j]*last[:,i])
            keep &= det==0
        for idx in np.flatnonzero(keep):
            rows=list(zip(map(int,first),map(int,other[idx]),map(int,last[idx])))
            for one,two in combinations(rows,2):
                aa,bb,cc=[one[(k+1)%3]*two[(k+2)%3]-one[(k+2)%3]*two[(k+1)%3] for k in range(3)]
                if aa or bb or cc:break
            else:
                assert np.array_equal(third[idx],anchor) or np.array_equal(third[idx],known)
                ranklow+=1;continue
            if not aa*bb*cc:continue
            point=[aa*bb*int(base)+aa*cc*int(val)+bb*cc*int(w) for base,val,w in zip(anchor,known,third[idx])];div=gcd(*point)
            if not div:continue
            point=[val//div for val in point];squares=[val**2 for val in point];assert not any(equations(np.array(squares,dtype=object)))
            nonzero+=1;a=squares[3]-squares[0];b=squares[1]-squares[0];center=squares[0]+a+b
            if len({center+i*a+j*b for i,j in product((-1,0,1),repeat=2)})==9:hits.add((center,*sorted((abs(a),abs(b)))))
    return ranklow,nonzero,sorted(hits)


def search(bound):
    groups=seeds(bound); third=np.unique((np.array(groups+[KNOWN])[:,None,:]*SIGNS).reshape(-1,7),axis=0)
    assert not equations(third**2).any()
    anchors=seeds(7); print(len(groups),len(third),len(anchors)*64*len(third),flush=True)
    for anchor in anchors:print(anchor,planes(np.array(anchor),third),flush=True)


if __name__=='__main__':
    bound=int(argv[1]);assert 1<=bound<=3000;search(bound)
