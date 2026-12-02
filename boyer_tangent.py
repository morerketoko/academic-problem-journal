from itertools import combinations
from math import isqrt, prod

from sympy import Poly, QQ, Rational, symbols


def square_ratio(counts):
    positive = [cell for cell in counts if cell > 0]
    return max((sum(isqrt(seed*cell)**2 == seed*cell for cell in positive)
                for seed in positive), default=0)


def run():
    variable = symbols('x')
    offsets = sorted(horizontal*825 + vertical*247 for horizontal in (-1,0,1) for vertical in (-1,0,1))
    known = Rational(180625,168)
    good = [shift for shift in offsets if isqrt(180625+168*shift)**2 == 180625+168*shift]
    assert len(good) == 7
    candidates = set()
    attempts = 0
    for subset in combinations(good,6):
        sextic = Poly(prod(variable+shift for shift in subset), variable, domain=QQ)
        value = sextic.eval(known)
        height = Rational(isqrt(int(value.p)),isqrt(int(value.q)))
        assert height**2 == value
        for base in (known,):
            for sign in (-1,1):
                for branch in subset:
                    shifted = variable-base
                    slope = sextic.diff().eval(base)/(2*height)
                    linear = height+slope*shifted
                    gap = -branch-base
                    quad = -(height+slope*gap+sign*gap**3)/gap**2
                    cubic = Poly(linear+quad*shifted**2+sign*shifted**3,variable,domain=QQ)
                    remainder = (cubic**2-sextic).exquo(Poly(shifted**2*(variable+branch),variable,domain=QQ))
                    for root in remainder.ground_roots():
                        if root != known and -root not in offsets and root > 0:
                            candidates.add(root)
                    attempts += 1
    sextic_count = len(candidates)
    for subset in combinations(good,4):
        quartic = Poly(prod(variable+shift for shift in subset),variable,domain=QQ)
        deriv = [quartic.diff((variable,order)) for order in (1,2,3)]
        value = quartic.eval(known)
        height = Rational(isqrt(int(value.p)),isqrt(int(value.q)))
        assert height**2 == value
        for sign in (-1,1):
            base, ordinate = known, height
            for _ in range(4):
                if not ordinate:
                    break
                slope = deriv[0].eval(base)/(2*ordinate)
                denominator = 2*sign*slope-deriv[2].eval(base)/6
                if not denominator:
                    break
                delta = -(slope**2+2*sign*ordinate-deriv[1].eval(base)/2)/denominator
                base += delta
                ordinate += slope*delta+sign*delta**2
                assert ordinate**2 == quartic.eval(base)
                if base > 0 and base != known and -base not in offsets:
                    candidates.add(base)
    hits = []
    for ratio in sorted(candidates):
        cells = [int(ratio.p+shift*ratio.q) for shift in offsets]
        if square_ratio(cells) >= 7:
            hits.append(str(ratio))
    assert square_ratio([180625+168*shift for shift in offsets]) == 7
    print('six-subsets:',len(list(combinations(good,6))),'cubics:',attempts,
          'sextic candidates:',sextic_count,'combined positive candidates:',len(candidates),'seven-square lifts:',hits)


if __name__ == '__main__':
    run()
