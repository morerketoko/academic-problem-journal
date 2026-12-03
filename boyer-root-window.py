from functools import lru_cache
from itertools import permutations, product
from math import gcd,isqrt
from sys import argv


grid=tuple(product((-1,0,1),repeat=2))


def area(first,second,third):
    return (second[0]-first[0])*(third[1]-first[1])-(second[1]-first[1])*(third[0]-first[0])


@lru_cache(None)
def divisors(value):
    small=[j for j in range(1,isqrt(value)+1) if value%j==0]
    return set(small)|{value//j for j in small}


def layouts():
    for pts in permutations(grid,3):
        if any(tuple((i*y,j*x) if swap else (i*x,j*y) for x,y in pts)<pts
               for i,j,swap in product((-1,1),(-1,1),(False,True))): continue
        start,mid,end=pts
        det=area(*pts)
        if not det: continue
        sign=1 if det>0 else -1
        yield abs(det),[(sign*area(start,pos,end),sign*area(start,mid,pos)) for pos in grid]


def scan(bound):
    hits=set(); collinear=set(); shapes=list(layouts())
    for span in range(4,bound+1,2):
        for step in range(2,span,2):
            den=4*step-2*span; num=span**2-2*step**2
            if den and num%den==0:
                root=num//den
                if root>0 and all(gcd(root+v,6)==1 for v in (0,step,span)):
                    collinear.add(step*(2*root+step))
            for det,weights in shapes:
                interp=[(s*step+t*span,s*step**2+t*span**2) for s,t in weights]
                defects=sorted((abs(det*quad-lin*lin),det*quad-lin*lin,lin) for lin,quad in interp if det*quad!=lin*lin)
                assert len(defects)>=3
                candidates=set()
                for _,delta,lin in defects[:3]:
                    for factor in divisors(abs(delta)):
                        for diff in (factor,-factor):
                            num=delta//diff-diff-2*lin
                            if num%(2*det)==0 and num>0: candidates.add(num//(2*det))
                for root in candidates:
                    if not all(gcd(root+v,6)==1 for v in (0,step,span)):continue
                    scaled=[det*root**2+2*root*lin+quad for lin,quad in interp]
                    if any(v%det for v in scaled):continue
                    vals=[v//det for v in scaled];cen=vals[4];offsets=sorted((abs(vals[5]-cen),abs(vals[7]-cen)))
                    if len(set(vals))==9 and gcd(cen,gcd(*offsets))==1 and sum(v>=0 and isqrt(v)**2==v for v in vals)>=7:
                        hits.add((cen,*offsets))
    return hits,collinear


if __name__=='__main__':
    hits,gaps=scan(int(argv[1]))
    if len(argv)>2 and argv[2]=='gp':
        print('read("boyer-gap-norm.gp");');print('foreach('+str(sorted(gaps))+',d,diffcache=Map();sumcache=Map();gapnorm(d));')
    else:print('noncollinear:',sorted(hits),'collinear gaps:',sorted(gaps))
