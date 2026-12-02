from itertools import combinations, product
from math import isqrt

from sympy import Matrix, Rational


GRID = list(product((-1,0,1),repeat=2))


def uniform(values):
    for entry in values:
        ratio = Rational(entry,values[0])
        if ratio<=0 or isqrt(ratio.p)**2!=ratio.p or isqrt(ratio.q)**2!=ratio.q:
            return False
    return True


def line(first,second):
    return Matrix([*first,1]).cross(Matrix([*second,1]))


def at(form,point):
    return form.dot(Matrix([*point,1]))


def audit():
    smooth = possible = 0
    for subset in combinations(GRID,5):
        kernel = Matrix([[hor**2,hor*ver,ver**2,hor,ver,1] for hor,ver in subset]).nullspace()
        if len(kernel)!=1:
            assert any(at(line(first,second),third)==0 for first,second,third in combinations(subset,3))
            continue
        aa,ab,bb,ac,bc,cc = kernel[0]
        form = Matrix([[2*aa,ab,ac],[ab,2*bb,bc],[ac,bc,2*cc]])
        if not form.det():
            continue
        smooth += 1
        vectors = [Matrix([*point,1]) for point in subset]
        possible += int(all(uniform([left.dot(form*right) for right in vectors if right!=left]) for left in vectors))
    two_lines = survivors = 0
    for triple in combinations(GRID,3):
        first = line(*triple[:2])
        if at(first,triple[2]):
            continue
        for pair in combinations([point for point in GRID if at(first,point)],2):
            second = line(*pair)
            if first[0]*second[1]==first[1]*second[0] or any(not at(first,point) and not at(second,point) for point in GRID):
                continue
            two_lines += 1
            survivors += int(uniform([at(second,point) for point in triple]) and uniform([at(first,point) for point in pair]))
    print('smooth conics:',smooth,'survivors:',possible,'two-line placements:',two_lines,'survivors:',survivors)
    assert possible==survivors==0


if __name__ == '__main__':
    audit()
