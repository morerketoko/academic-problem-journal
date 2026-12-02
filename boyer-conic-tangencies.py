from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, lcm

from sympy import Matrix


def primitive(values):
    scale = lcm(*(int(value.q) for value in values))
    raw = [int(value*scale) for value in values]
    divisor = gcd(*raw) * (1 if next(value for value in raw if value) > 0 else -1)
    return tuple(value//divisor for value in raw)


def census():
    grid = [Matrix([1, a, b]) for a,b in product((-1,0,1),repeat=2)]
    seen = set(); counts = Counter(); survivors = []
    for five in combinations(range(9),5):
        constraints = Matrix([[1,a*a,b*b,2*a,2*b,2*a*b] for idx in five for _,a,b in [grid[idx]]])
        basis = constraints.nullspace()
        if len(basis)!=1:
            continue
        key = primitive(basis[0]); aa,bb,cc,ab,ac,bc = key
        dual = Matrix([[aa,ab,ac],[ab,bb,bc],[ac,bc,cc]])
        if not dual.det() or key in seen:
            continue
        seen.add(key)
        tangent = [idx for idx,line in enumerate(grid) if line.dot(dual*line)==0]
        groups = []
        for idx in tangent:
            for group in groups:
                other = group[0]; witness = next(pos for pos in tangent if pos not in (idx,other))
                point = dual*grid[witness]
                check = int(grid[idx].dot(point)*grid[other].dot(point))
                assert check
                if check>0 and isqrt(check)**2==check:
                    group.append(idx);break
            else:
                groups.append([idx])
        counts[len(tangent),tuple(sorted(map(len,groups)))]+=1
        for group in groups:
            if len(group)>=5:survivors.append((key,group))
    return sorted(counts.items()),survivors


def triangle_census(branches=3):
    grid = [Matrix([1,a,b]) for a,b in product((-1,0,1),repeat=2)]
    records = []; compatible = []
    for four in combinations(range(9),4):
        if any(Matrix.hstack(*(grid[idx] for idx in triple)).det()==0 for triple in combinations(four,3)):
            continue
        basis = Matrix([[1,a*a,b*b,2*a,2*b,2*a*b] for idx in four for _,a,b in [grid[idx]]]).nullspace()
        def matrix(column):
            aa,bb,cc,ab,ac,bc = primitive(column)
            return Matrix([[aa,ab,ac],[ab,bb,bc],[ac,bc,cc]])
        left,right = map(matrix,basis)
        adj0,adj1,adjs = [mat.adjugate() for mat in (left,right,left+right)]
        for triple in combinations(sorted(set(range(9))-set(four)),3):
            concurrent=not Matrix.hstack(*(grid[idx] for idx in triple)).det()
            if concurrent and branches==3:continue
            equations=[]
            for first,second in combinations(triple,2):
                point=grid[first].cross(grid[second]); aa,cc,total=[int(point.dot(mat*point)) for mat in (adj0,adj1,adjs)]
                equations.append((aa,total-aa-cc,cc))
            candidates=[]
            for aa,bb,cc in equations:
                assert (aa,bb,cc)!=(0,0,0)
                if not aa:
                    candidates.append((1,0))
                    if bb:candidates.append((-cc,bb))
                else:
                    disc=bb*bb-4*aa*cc
                    if disc>=0 and isqrt(disc)**2==disc:
                        candidates.extend((root,2*aa) for root in set((-bb+isqrt(disc),-bb-isqrt(disc))))
            normalized=set()
            for num,den in candidates:
                divisor=gcd(num,den)*(1 if (den or num)>0 else -1)
                if (num//divisor,den//divisor) in normalized:continue
                normalized.add((num//divisor,den//divisor))
                shared=sum(a*num*num+b*num*den+c*den*den==0 for a,b,c in equations)
                if 6-(2*bool(shared) if concurrent else shared)!=branches:continue
                dual=num*left+den*right
                if not dual.det() or any(grid[idx].dot(dual*grid[idx])==0 for idx in triple):continue
                records.append((four,triple));ok=True
                for idx in four[1:]:
                    witness=next(pos for pos in four if pos not in (four[0],idx));point=dual*grid[witness]
                    check=int(grid[four[0]].dot(point)*grid[idx].dot(point));assert check
                    ok &= check>0 and isqrt(abs(check))**2==check
                if ok:compatible.append((four,triple,primitive(dual)))
    return len(records),compatible


if __name__=='__main__':
    print(census());print(triangle_census());print(triangle_census(4))
