from collections import Counter
from functools import lru_cache
from itertools import combinations,permutations,product
from math import gcd,isqrt
from sys import argv


GRID=tuple(product((-1,0,1),repeat=2));ROOTS=(23,205,289,373,425,527,565)


def canonical(pair):
    return min(tuple((s*p[key],t*p[1-key]) for p in pair) for key in (0,1) for s,t in product((-1,1),repeat=2))


@lru_cache(None)
def differences(delta):
    return [(lo,hi) for f in range(1,isqrt(delta)+1) if not delta%f and (delta//f-f)%2==0 for lo,hi in [((delta//f-f)//2,(delta//f+f)//2)]]


def square(n):return n>=0 and isqrt(n)**2==n


def check_shapes():
    counts=Counter()
    for u,v in combinations(GRID,2):
        for more in combinations(sorted(set(GRID)-{u,v}),5):
            slopes=[(v[1]-u[1])*(i-u[0])-(v[0]-u[0])*(j-u[1]) for i,j in more];nonzero=list(filter(None,slopes))
            if min(nonzero)<0<max(nonzero):counts['bounded']+=1
            else:assert len(set(nonzero))<len(nonzero);counts['equal']+=1
    return counts


def search_pair(lower,upper):
    delta=upper-lower;hits=set();height=upper+2*delta
    for u,v in PLACES:
        dx,dy=v[0]-u[0],v[1]-u[1];g=gcd(dx,dy)
        if delta%g:continue
        a0,b0=(delta//dx,0) if dx and delta%dx==0 else (0,delta//dy)
        c0=lower-u[0]*a0-u[1]*b0;sa,sb=dy//g,-dx//g;sc=-u[0]*sa-u[1]*sb
        forms=[(c0+i*a0+j*b0,sc+i*sa+j*sb) for i,j in GRID];counts=Counter();outside=set();fixed=sum(square(c) for c,s in forms if not s)
        for c,s in forms:
            if not s:continue
            limit=c+abs(s)*height
            if limit<0:continue
            for root in range(isqrt(max(0,c-abs(s)*height)-1)+1 if c-abs(s)*height>0 else 0,isqrt(limit)+1):
                num=root*root-c
                if not num%s:counts[num//s]+=1
        for (c,s),(other,step) in combinations(forms,2):
            if not s or s!=step or c==other:continue
            for lo,_ in differences(abs(c-other)):
                num=lo*lo-min(c,other)
                if not num%s and abs(num//s)>height:outside.add(num//s)
        for t in outside|{k for k,n in counts.items() if n+fixed>=7}:
            cc,aa,bb=c0+t*sc,a0+t*sa,b0+t*sb;values={cc+i*aa+j*bb for i,j in GRID}
            if len(values)==9 and sum(map(square,values))>=7:
                div=gcd(cc,aa,bb);hits.add((cc//div,min(abs(aa),abs(bb))//div,max(abs(aa),abs(bb))//div))
    return hits


PLACES=sorted({canonical(pair) for pair in permutations(GRID,2)})
if __name__=='__main__':
    print(check_shapes(),len(PLACES),flush=True)
    anchors={(lo**2,hi**2) for lo,hi in combinations(ROOTS,2)} if argv[1]=='anchors' else {(lo**2,hi**2) for gap in map(int,argv[1:]) for lo,hi in differences(gap)}
    hits=set()
    for lo,hi in sorted(anchors):hits.update(search_pair(lo,hi))
    print(len(anchors),sorted(hits))
