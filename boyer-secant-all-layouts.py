from itertools import combinations,product
from sys import argv


grid=tuple(product((-1,0,1),repeat=2))


def canonical(slots):
    return min(tuple(sorted((a*y,b*x) if swap else (a*x,b*y) for x,y in slots)) for a,b,swap in product((-1,1),(-1,1),(0,1)))


def setup(slots):
    slots=list(slots)
    i,j=slots[:2];ind=next(k for k,(a,b) in enumerate(slots) if (a-i[0])*(j[1]-i[1])!=(b-i[1])*(j[0]-i[0]))
    slots[3],slots[ind]=slots[ind],slots[3]
    matrix='['+';'.join(f'1,{a},{b}' for a,b in slots)+']'
    print(f'evalmat={matrix};quot=matker(evalmat~)~;if(matsize(quot)!=[4,7],error("layout"));')
    families=[];seeds={(1,)*7}
    for a,b in ((1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1),(1,2),(1,-2)):
        levels=[a*i+b*j for i,j in slots];vals=sorted(set(levels));groups=[vals.index(t) for t in levels]
        distances=tuple(v-vals[0] for v in vals)
        if '--elliptic' in argv and distances in ((0,1,2,4),(0,2,3,4)):
            pattern=(7,13,17,23) if distances==(0,1,2,4) else (23,17,13,7)
            seeds.add(tuple(pattern[g] for g in groups))
        if len(vals)!=3:continue
        assert vals[0]+vals[2]==2*vals[1]
        if '--progression' in argv:
            seeds.update(tuple(pattern[g] for g in groups) for pattern in ((1,5,7),(7,5,1)))
        first={groups.index(g) for g in (0,1,2)}
        for signs in product((-1,1),repeat=4):
            it=iter(signs);families.append([(1 if j in first else next(it))*(g+1) for j,g in enumerate(groups)])
    for seed in sorted(seeds):
        print(f'base={list(seed)}~;if(mix(base,base)!=[0,0,0,0]~,error("seed"));')
        for q,r in combinations(families,2):print(f'degpair({q},{r});')


if __name__=='__main__':
    print('read("boyer-secant-planes.gp");read("boyer-secant-mixed.gp");read("boyer-secant-degenerate.gp");')
    patterns=sorted({canonical(slots) for slots in combinations(grid,7)})
    for slots in patterns:
        setup(slots);print('print([total,dcounts,#moving,visits,openpts,isolated]);')
