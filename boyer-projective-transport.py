from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, isqrt


GRID=tuple((1,a,b) for a,b in product((-1,0,1),repeat=2))


def dot(p,q):return sum(a*b for a,b in zip(p,q))


def cross(p,q):return tuple(p[(j+1)%3]*q[(j+2)%3]-p[(j+2)%3]*q[(j+1)%3] for j in range(3))


def norm(v):
    div=gcd(*v)*(1 if next(val for val in v if val)>0 else -1)
    return tuple(val//div for val in v)


def frame(points):
    base=points[:3];last=points[3]
    cof=[cross(base[(j+1)%3],base[(j+2)%3]) for j in range(3)]
    weights=[dot(row,last) for row in cof]
    if not all(weights) or not dot(base[0],cof[0]):return None
    return tuple(tuple(weight*val for val in vec) for weight,vec in zip(weights,base))


def frame_maps():
    targets=list(filter(None,map(frame,permutations(GRID,4))));maps=set()
    for source in filter(None,map(frame,combinations(GRID,4))):
        adj=[cross(source[(j+1)%3],source[(j+2)%3]) for j in range(3)]
        for target in targets:
            maps.add(norm(tuple(sum(target[k][i]*adj[k][j] for k in range(3)) for i in range(3) for j in range(3))))
    return targets,maps


def sweep():
    assert all(any(abs(dot(p,cross(q,r)))==1 for p,q,r in combinations(sub,3)) for sub in combinations(GRID,7))
    targets,maps=frame_maps()
    incidence=Counter();best=Counter();weights=Counter();hits=set();near=set();known=(180625,138600,41496)
    for mat in maps:
        rows=(mat[:3],mat[3:6],mat[6:]);image=tuple(norm(tuple(dot(row,pt) for row in rows)) for pt in GRID)
        overlap=sum(pt in GRID for pt in image);incidence[overlap]+=1
        if overlap>=7:
            scales=[dot(rows[0],src) for src,dst in zip(GRID,image) if dst in GRID]
            compatible=all(val*scales[0]>0 and isqrt(val*scales[0])**2==val*scales[0] for val in scales)
            weights[overlap,not any(rows[0][1:]),compatible]+=1
        center,aa,bb=norm(tuple(dot(col,known) for col in zip(*rows)))
        if center<=0 or len({0,abs(aa),abs(bb),abs(aa+bb),abs(aa-bb)})!=5:continue
        values=[center+i*aa+j*bb for _,i,j in GRID];count=sum(val>=0 and isqrt(val)**2==val for val in values)
        best[count]+=1
        if count>=7:hits.add((center,*sorted((abs(aa),abs(bb)))))
        if count==6:near.add((center,*sorted((abs(aa),abs(bb)))))
    print(len(targets),len(maps),sorted(incidence.items()),sorted(best.items()),sorted(hits))
    print(sorted(weights.items()))
    print('six-square intermediates',sorted(near))
    for seed in near:
        for mat in maps:
            raw=tuple(dot(seed,mat[j::3]) for j in range(3));center,aa,bb=norm(raw)
            if center<=0 or len({0,abs(aa),abs(bb),abs(aa+bb),abs(aa-bb)})!=5:continue
            count=0
            for idx,(_,i,j) in enumerate(GRID):
                val=center+i*aa+j*bb;count+=val>=0 and isqrt(val)**2==val
                if idx-count>=2:break
            if count>=7:hits.add((center,*sorted((abs(aa),abs(bb)))))
    print('two-step seven-square hits',sorted(hits))


if __name__=='__main__':sweep()
