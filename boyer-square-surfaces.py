from collections import Counter
from fractions import Fraction
from math import isqrt
from itertools import combinations,product
from runpy import run_path


helpers=run_path('boyer-line-sections.py');cross=helpers['cross'];norm=helpers['norm'];square=helpers['square']
cells=tuple((1,i,j) for i,j in product((-1,0,1),repeat=2))


def audit():
    hist=Counter()
    for seven in combinations(cells,7):
        vertices={norm(cross(a,b)) for a,b in combinations(seven,2)}
        geometric=rational=0
        for p in vertices:
            vals=[sum(a*b for a,b in zip(f,p)) for f in seven];nonzero=[v for v in vals if v]
            assert len(nonzero)>=4
            if len(nonzero)!=4:continue
            geometric+=8
            if all(square(Fraction(v,nonzero[0])) for v in nonzero):rational+=8
        hist[geometric,rational]+=1
    return hist


if __name__=='__main__':
    table=audit();assert table=={(16,0):4,(24,0):18,(32,0):12,(40,0):2};print(sorted(table.items()))
    values=[180625+i*138600+j*41496 for _,i,j in cells];roots=[isqrt(v) for v in values if v>=0 and isqrt(v)**2==v]
    assert len(set(values))==9 and len(roots)==7
    pts={(i*roots[0],j*roots[1],*roots[2:]) for i,j in product((-1,1),repeat=2)}
    assert len(pts)==4 and all(pt[-1]==roots[-1]!=0 for pt in pts)
    print('Bremner signed-plane control:',len(pts))
