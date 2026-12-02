from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, lcm

from sympy import Matrix, Poly, ZZ, symbols


GRID = Matrix([[1,hor,ver] for hor,ver in product((-1,0,1),repeat=2)])
VARIABLE = symbols('t')


def primitive(matrix):
    scale = lcm(*(int(value.q) for value in matrix))
    scaled = [int(value*scale) for value in matrix]
    common = gcd(*scaled)
    return Matrix(matrix.rows,matrix.cols,[value//common for value in scaled])


def conics(seed):
    cells = list(map(int,GRID*Matrix(seed)))
    good = [index for index,val in enumerate(cells) if val>0 and isqrt(val)**2==val]
    for mask in combinations(good,4):
        positions = GRID[list(mask),:]
        ker = positions.T.nullspace()
        if len(ker)!=1 or 0 in ker[0]:
            continue
        coeff = ker[0]
        starts = [isqrt(cells[slot]) for slot in mask]
        end = -(coeff[1]*starts[1]+coeff[2]*starts[2]*VARIABLE)/(coeff[3]*starts[3])
        eq = Poly(coeff[1]+coeff[2]*VARIABLE**2+coeff[3]*end**2,VARIABLE)
        for root in eq.ground_roots():
            delta = (0,1,root,end.subs(VARIABLE,root))
            values = Matrix([[v**2,2*v*w,w**2] for v,w in zip(starts,delta)])
            raw = positions[:3,:].inv()*values[:3,:]
            assert positions*raw==values
            if raw.det():
                yield frozenset(mask),primitive(raw)


def intersection(first, inv_second):
    transform = inv_second*first
    rows = [list(map(int,row)) for row in transform.tolist()]
    coeff = [0]*5
    for left,right in product(range(3),repeat=2):
        coeff[left+right] += rows[0][left]*rows[2][right]-rows[1][left]*rows[1][right]
    assert any(coeff)
    poly = Poly.from_list(coeff[::-1],VARIABLE,domain=ZZ)
    coords = [(int(r.q),int(r.p)) for r in poly.ground_roots()]
    if not coeff[-1]:
        coords.append((0,1))
    for den,num in coords:
        point = primitive(first*Matrix([den**2,den*num,num**2]))
        check = inv_second*point
        assert check[0]*check[2]==check[1]**2
        yield tuple(map(int,point))


def run():
    sources = [(180625,138600,41496),(625,600,264),(83521,73320,3960)]
    catalog = {}
    for source in sources:
        for mask,base in conics(source):
            for swap,one,two in product((False,True),(-1,1),(-1,1)):
                action = Matrix([[1,0,0],[0,0,one],[0,two,0]]) if swap else Matrix.diag(1,one,two)
                mat = action*base
                inv = primitive(mat.inv())
                dual = primitive(inv.T*Matrix([[0,0,1],[0,-2,0],[1,0,0]])*inv)
                key = tuple(dual if next(v for v in dual if v)>0 else -dual)
                labels = {tuple(GRID[i,:]*action.inv()) for i in mask}
                newmask = frozenset(i for i in range(9) if tuple(GRID[i,:]) in labels)
                if key in catalog:
                    assert newmask==catalog[key][0]
                else:
                    catalog[key] = (newmask,mat,inv)
    tested = 0
    points = set()
    for (left,mat,_),(right,__,inv) in combinations(catalog.values(),2):
        if len(left|right)<7:
            continue
        tested += 1
        for center,big,small in intersection(mat,inv):
            points.add((abs(center),max(abs(big),abs(small)),min(abs(big),abs(small))))
    counts = Counter()
    hits = []
    for center,big,small in sorted(points):
        cells = [center+hor*big+ver*small for hor,ver in product((-1,0,1),repeat=2)]
        if len(set(cells))<9:
            counts['degenerate'] += 1
            continue
        count = sum(value>=0 and isqrt(value)**2==value for value in cells)
        scaled = max(sum(anchor*value >= 0 and isqrt(anchor*value)**2 == anchor*value for value in cells) for anchor in cells if anchor)
        assert scaled < 7 or (center,big,small) == sources[0]
        counts[count] += 1
        if count>=7:
            hits.append((center,big,small))
    assert sources[0] in hits
    print('conics:',len(catalog),'pairs:',tested,'intersection classes:',len(points),'counts:',dict(counts),'hits:',hits)


if __name__ == '__main__':
    run()
