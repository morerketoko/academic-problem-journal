from fractions import Fraction
from itertools import combinations,product
from math import gcd,isqrt
from collections import Counter


def cross(a,b):
    return tuple(a[j-2]*b[j-1]-a[j-1]*b[j-2] for j in range(3))


def norm(v):
    div=gcd(*v)
    if not div:return ()
    if next(x for x in v if x)<0:div=-div
    return tuple(x//div for x in v)


def square(x):
    return x>0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator


def audit():
    cells=[(1,i,j) for i,j in product((-1,0,1),repeat=2)]
    joins={norm(cross(a,b)) for a,b in combinations(cells,2)}
    pts={norm(cross(a,b)) for a,b in combinations(joins,2)}
    duplicates={norm(tuple(x-y for x,y in zip(a,b))) for a,b in combinations(cells,2)}
    counts=Counter();left=set()
    for p in sorted(pts-set(cells)-duplicates):
        for seven in combinations(cells,7):
            buckets={};ok=True
            for a in seven:
                v=cross(a,p);line=norm(v)
                if line not in buckets:buckets[line]=v
                else:
                    j=next(j for j in range(3) if v[j]); ok &= square(Fraction(v[j],buckets[line][j]))
            if len(buckets)>4:continue
            counts[len(buckets),ok]+=1
            if ok:left.add((p,seven))
    assert (len(joins),len(pts),counts)==(20,69,{(3,False):8,(4,False):248})
    print(len(joins),len(pts),sorted(counts.items()),len(left));return left


if __name__=='__main__':
    assert not audit()


def tangent_five():
    from sympy import Matrix, ilcm
    cells=[(1,i,j) for i,j in product((-1,0,1),repeat=2)]
    distinct=set();compatible=[];total=0
    for five in combinations(cells,5):
        mat=Matrix([[a*a,b*b,c*c,2*a*b,2*a*c,2*b*c] for a,b,c in five]);basis=mat.nullspace()
        if len(basis)!=1:
            assert any(not sum(x*y for x,y in zip(cross(p,q),r)) for p,q,r in combinations(five,3))
            continue
        raw=basis[0];co=norm(tuple(int(v*ilcm(*(x.q for x in raw))) for v in raw))
        a,b,c,d,e,f=co;matrix=Matrix([[a,d,e],[d,b,f],[e,f,c]])
        if not matrix.det():continue
        total+=1;distinct.add(co);ok=True
        for p,q in combinations(five,2):
            r=next(v for v in five if v not in (p,q));point=matrix*Matrix(r)
            x,y=(int((Matrix(v).T*point)[0]) for v in (p,q));assert x*y
            if not square(Fraction(x,y)):ok=False;break
        if ok:compatible.append((co,five))
    assert (total,len(distinct),len(compatible))==(28,18,0)
    print('tangent five:',total,len(distinct),len(compatible));return compatible


if __name__=='__main__':
    assert not tangent_five()
