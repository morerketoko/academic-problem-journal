from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm

from sympy import Matrix, symbols, roots

from boyer_linear_roots import GRID


def run(height):
    source = (180625,138600,41496)
    grid = Matrix([[1,hor,ver] for hor,ver in GRID])
    initial = [int(item) for item in grid*Matrix(source)]
    good = [index for index,value in enumerate(initial) if isqrt(value)**2==value]
    variable = symbols('x')
    slopes = sorted({Fraction(num,den) for den in range(1,height+1) for num in range(-height,height+1)})
    families = tried = 0
    winners = set()
    for mask in combinations(good,4):
        coords = grid[list(mask),:]
        kernel = coords.T.nullspace()
        if len(kernel)!=1 or 0 in kernel[0]:
            continue
        coeffs = kernel[0]
        starts = [isqrt(initial[index]) for index in mask]
        end = -(coeffs[1]*starts[1]+coeffs[2]*starts[2]*variable)/(coeffs[3]*starts[3])
        for root in roots(coeffs[1]+coeffs[2]*variable**2+coeffs[3]*end**2,variable):
            if not root.is_Rational:
                continue
            tangent = [0,1,root,end.subs(variable,root)]
            bases = Matrix([[begin**2,2*begin*delta,delta**2] for begin,delta in zip(starts,tangent)])
            polynomials = coords[:3,:].inv()*bases[:3,:]
            assert coords*polynomials==bases
            families += 1
            seed_params = {Fraction(0)}
            for idx in set(good)-set(mask):
                const,linear,quad = map(Fraction,grid[idx,:]*polynomials)
                for slope in slopes:
                    if slope**2!=quad:
                        seed_params.add((linear-2*isqrt(initial[idx])*slope)/(slope**2-quad))
            denominator = lcm(*(int(item.q) for item in polynomials))
            rows = [list(map(int,row)) for row in (denominator*polynomials).tolist()]
            for param in seed_params:
                tried += 1
                num,den = param.as_integer_ratio()
                center,first,second = [const*den**2+linear*den*num+quad*num**2 for const,linear,quad in rows]
                common = gcd(center,first,second)
                if not common:
                    continue
                center,first,second = center//common,abs(first)//common,abs(second)//common
                cells = [center+hor*first+ver*second for hor,ver in GRID]
                if len(set(cells))==9 and sum(value>=0 and isqrt(value)**2==value for value in cells)>=7:
                    winners.add((center,max(first,second),min(first,second)))
    print('four-cell ruled families:',families,'family-parameter visits:',tried,'primitive hits:',sorted(winners))
    assert source in winners


if __name__ == '__main__':
    run(30)
