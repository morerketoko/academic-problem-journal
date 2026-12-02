from itertools import combinations, product

from sympy import Matrix, Poly, QQ, Rational, primerange, sqrt, symbols


def classify():
    correlation = symbols('h')
    slots = [Matrix([[first,second]]) for first,second in ((1,0),(0,1),(1,1),(1,-1))]
    candidates = set()
    admissible = []
    for chosen in combinations(range(4),2):
        inverse = Matrix.vstack(*(slots[index] for index in chosen)).inv()
        other = [slot*inverse for index,slot in enumerate(slots) if index not in chosen]
        for signs in product((-1,1),repeat=2):
            lines = Matrix.vstack(*(sign*row for sign,row in zip(signs,other)))
            horizontal,vertical = lines.inv()*Matrix([-1,-1])
            tests = [correlation**2-2*horizontal*vertical*correlation+horizontal**2+vertical**2-1]
            tests += [first**2+2*first*second*correlation+second**2-1 for first,second in lines.tolist()]
            for test in tests:
                equation = Poly(test,correlation,domain=QQ)
                assert not equation.is_zero
                for root in equation.ground_roots():
                    if abs(root)>=1:
                        continue
                    candidates.add(root)
                    if all(sqrt((1+sign*root)*Rational(1,2)).is_Rational for sign in (-1,1)):
                        admissible.append((chosen,signs,root))
    print('rational interior collision candidates:',sorted(candidates),'realizable exceptions:',admissible)
    assert not admissible


def bremner_sieve():
    slots = Matrix([[1,0],[0,1],[1,1],[1,-1]])
    layouts = {}
    for chosen in combinations(range(4),2):
        other = [index for index in range(4) if index not in chosen]
        doubled = 2*slots[other,:]*slots[list(chosen),:].inv()
        for relative,first,second in product((-1,1),repeat=3):
            layouts[chosen,relative,first,second] = [(int(sign*left),int(sign*relative*right)) for (left,right),sign in zip(doubled.tolist(),(first,second))]
    initial = len(layouts)
    known = ((0,3),1,-1,-1)
    def forms(horizontal,vertical):
        center = 180625*(horizontal**2+vertical**2)
        offsets = [2*(real*horizontal-imag*vertical)*(real*vertical+imag*horizontal) for real,imag in ((385,180),(408,119))]
        return center,*offsets
    center,left,right = forms(1,0)
    assert all(sqrt(4*center+2*(aa*left+bb*right)).is_Integer for aa,bb in layouts[known])
    discarded = {}
    for prime,modulus in [(2,256),(3,81),(5,125),(7,49)]+[(int(p),int(p)) for p in primerange(11,2000)]:
        residues = {number**2%modulus for number in range(modulus)}
        points = [forms(t,1) for t in range(modulus)]+[forms(1,t) for t in range(0,modulus,prime)]
        points = [point for point in points if point[0]%modulus in residues]
        rejected = [key for key,lines in layouts.items() if not any(all((4*center+2*(aa*left+bb*right))%modulus in residues for aa,bb in lines) for center,left,right in points)]
        for key in rejected:
            del layouts[key]
        if rejected:
            discarded[modulus] = len(rejected)
    assert known in layouts
    print('Bremner direction layouts:',initial,'excluded:',discarded,'remaining:',len(layouts),'known retained:',known in layouts)


if __name__=='__main__':
    classify()
    bremner_sieve()
