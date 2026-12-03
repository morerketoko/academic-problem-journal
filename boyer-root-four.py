from fractions import Fraction
from itertools import permutations,combinations
from math import gcd,isqrt,lcm
from runpy import run_path


base=run_path('boyer-root-window.py')
grid,area=base['grid'],base['area']


def relation(points):
    return tuple((-1)**j*area(*(points[:j]+points[j+1:])) for j in range(4))


def primitive(values):
    den=lcm(*(v.denominator for v in values))
    cells=[int(v*den*den) for v in values]
    common=gcd(*cells)
    if isqrt(common)**2!=common:return None
    cells=[v//common for v in cells]
    if len(set(cells))!=9 or sum(v>=0 and isqrt(v)**2==v for v in cells)<7:return None
    return cells[4],*sorted((abs(cells[4]-cells[5]),abs(cells[4]-cells[7])))


def classify(offsets,signed=False):
    hits=set();free=0;positive=0
    for pts in permutations(grid,4):
        rel=relation(pts);linear=sum(w*u for w,u in zip(rel,offsets));quad=sum(w*u*u for w,u in zip(rel,offsets))
        if not linear:
            free+=not quad
            continue
        root=Fraction(-quad,2*linear)
        if not signed and root<=0:continue
        positive+=1
        anchors=next(tri for tri in combinations(range(4),3) if area(*(pts[j] for j in tri)))
        start,mid,end=(pts[j] for j in anchors);d=area(start,mid,end)
        first,second,third=((root+offsets[j])**2 for j in anchors)
        values=[first+(area(start,pos,end)*(second-first)+area(start,mid,pos)*(third-first))/d for pos in grid]
        assert all(values[grid.index(pos)]==(root+u)**2 for pos,u in zip(pts,offsets))
        result=primitive(values)
        if result:hits.add(result)
    return positive,free,sorted(hits)


def exceptions():
    from sympy import Poly,symbols
    t=symbols('t');ratios=set()
    for a,b,c,d in {relation(pts) for pts in permutations(grid,4)}:
        if not all((a,b,c,d)):continue
        v=-(b*t+d)/c
        for u in Poly(b*t*t+c*v*v+d,t).ground_roots():
            val=v.subs(t,u)
            if 0<u<val<1:ratios.add((Fraction(int(u.p),int(u.q)),Fraction(int(val.p),int(val.q))))
    return ratios


if __name__=='__main__':
    exceptional=exceptions();print('exception:',exceptional)
    assert exceptional=={(Fraction(1,4),Fraction(3,4))}
    for offsets in ((0,1,2,3),(0,1,3,4),(0,84,168,220)):
        print(offsets,classify(offsets))
    signed_ap=classify((0,1,2,3),signed=True)
    print('signed progression:',signed_ap)
    assert signed_ap[1:]==(0,[])
