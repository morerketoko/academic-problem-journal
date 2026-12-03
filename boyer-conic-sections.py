from itertools import combinations,product
from runpy import run_path


helpers=run_path('boyer-line-sections.py');cross=helpers['cross'];norm=helpers['norm']
cells=tuple((1,i,j) for i,j in product((-1,0,1),repeat=2))


def dot(a,b):return sum(x*y for x,y in zip(a,b))


def configs():
    for seven in combinations(cells,7):
        for size in range(3,7):
            for sec in combinations(seven,size):
                tang=tuple(x for x in seven if x not in sec)
                vertices=sorted({norm(cross(p,q)) for p,q in combinations(sec,2)})
                inc={p:{i for i,line in enumerate(sec) if not dot(p,line)} for p in vertices}
                for n in range(1,min(4,len(vertices))+1):
                    for pts in combinations(vertices,n):
                        counts=[sum(i in inc[p] for p in pts) for i in range(size)]
                        if max(counts)>2 or n+2*size-sum(counts)>4:continue
                        if any(not dot(cross(a,b),c) for a,b,c in combinations(pts,3)):continue
                        if any(not dot(cross(a,b),c) for a,b,c in combinations(tang,3)):continue
                        assert len(pts)+len(tang)>=5
                        yield seven,pts,tang


def canonical(config):
    return min(tuple(tuple(sorted(norm((c,s*b,t*a) if swap else (c,s*a,t*b)) for c,a,b in group)) for group in config)
               for s,t,swap in product((-1,1),(-1,1),(0,1)))


if __name__=='__main__':
    cases=set(map(canonical,configs()));print('read("boyer-conic-sections.gp");')
    for seven,pts,tang in sorted(cases):
        print('checkconic('+','.join(str(list(map(list,group))) for group in (seven,pts,tang))+');')
    print('if([ncases,models,after,#surv]!=[864,15,0,0],error("conic certificate"));print([ncases,models,after,#surv]);')
