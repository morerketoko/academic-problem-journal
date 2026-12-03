from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from runpy import run_path
from sympy import Poly, Rational, symbols


ratio, variable=symbols('t x')
layouts=run_path('boyer-root-window.py')['layouts']


@lru_cache(None)
def bad_values(expr):
    poly=Poly(expr,ratio)
    if poly.is_zero:return None
    return frozenset(t for t in poly.ground_roots() if 0<t<1)


def exceptional(det,weights):
    defects=[];resultants={}
    for s,t in weights:
        lin=s*ratio+t;quad=det*(s*ratio**2+t)
        defects.append((lin,quad,bad_values(lin**2-quad)))
    for i,j in combinations(range(6),2):
        a,b,_=defects[i];c,d,_=defects[j]
        resultants[i,j]=bad_values((b-d)**2-4*a*(a-c)*(b-d)+4*b*(a-c)**2)
    for subset in combinations(range(6),4):
        common=None
        for triple in combinations(subset,3):
            events=[defects[i][2] for i in triple]+[resultants[pair] for pair in combinations(triple,2)]
            if None in events:continue
            failed=set().union(*events)
            common=failed if common is None else common&failed
        assert common is not None
        yield subset,common


def branch_count(det,weights,subset,value):
    points=set()
    for i in subset:
        s,t=weights[i];linear=s*value+t;constant=det*(s*value**2+t)
        for factor,multiplicity in Poly(variable**2+2*linear*variable+constant,variable).factor_list()[1]:
            if multiplicity%2:points.add(factor.monic())
    return sum(poly.degree() for poly in points)


def run():
    low=Counter();counts=Counter();cases=0
    for det,grid in layouts():
        weights=[pair for pair in grid if pair not in ((0,0),(det,0),(0,det))]
        for subset,values in exceptional(det,weights):
            cases+=1
            for value in values:
                branches=branch_count(det,weights,subset,value)
                counts[branches]+=1
                if branches<5:low[value,branches]+=1
    print(cases,sorted(counts.items()),sorted(low.items()))
    assert cases==855 and not counts


def collinear():
    grid=tuple((i,j) for i in (-1,0,1) for j in (-1,0,1));cases=0;special=set()
    for start,mid,end in permutations(grid,3):
        if any(a+c!=2*b for a,b,c in zip(start,mid,end)):continue
        dx,dy=mid[0]-start[0],mid[1]-start[1]
        forms=[]
        for i,j in grid:
            if (i,j) in (start,mid,end):continue
            i-=start[0];j-=start[1]
            forms.append((i*dx if dx else j*dy,dx*j-dy*i))
        for subset in combinations(forms,4):
            cases+=1
            for (k,v),(l,w) in combinations(subset,2):
                if v==w:
                    assert k!=l
                    continue
                c=Rational(l*v-k*w,w-v)
                for center in Poly(2*variable**2-2*c*variable-c,variable).ground_roots():
                    if center<=0:continue
                    middle=center**2+center+Rational(1,2)
                    if Poly(variable**2-middle,variable).ground_roots():
                        special.add(center)
    print('collinear',cases,sorted(special))
    assert cases==240 and not special


if __name__=='__main__':run();collinear()
