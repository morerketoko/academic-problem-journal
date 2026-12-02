from itertools import combinations, product
from math import gcd, isqrt
from collections import Counter


def cross(p,q):
    row=tuple(p[(idx+1)%3]*q[(idx+2)%3]-p[(idx+2)%3]*q[(idx+1)%3] for idx in range(3))
    scale=gcd(*row)*(1 if next(v for v in row if v)>0 else -1)
    return tuple(v//scale for v in row)


def dot(p,q):return sum(a*b for a,b in zip(p,q))


def census():
    grid=[(1,a,b) for a,b in product((-1,0,1),repeat=2)]
    vertices=sorted({cross(p,q) for p,q in combinations(grid,2)})
    total=Counter(); allowed=Counter();examples=[]
    for pts in combinations(vertices,4):
        if any(dot(cross(a,b),c)==0 for a,b,c in combinations(pts,3)):continue
        incid=[[idx for idx,p in enumerate(pts) if not dot(line,p)] for line in grid]
        edges=[idx for idx,v in enumerate(incid) if len(v)==2]
        if len(edges)<4 or any(sum(k in incid[idx] for idx in edges)<2 for k in range(4)):continue
        base=pts[:3];last=pts[3]; transforms=[]
        for idx in range(3):
            line=cross(base[(idx+1)%3],base[(idx+2)%3]);transforms.append((dot(line,last),dot(line,base[idx])))
        common=transforms[0][1]*transforms[1][1]*transforms[2][1]
        lines=[tuple(dot(line,base[k])*transforms[k][0]*(common//transforms[k][1]) for k in range(3)) for line in grid]
        def test(line,a,b):
            u,v,w=line;c=-a-b
            return -(b*u-c*v)**2+2*a*w*(b*u+c*v)-(a*w)**2
        candidates=set()
        for idx,line in enumerate(lines):
            if idx in edges:continue
            aa,cc=test(line,1,0),test(line,0,1);bb=test(line,1,1)-aa-cc
            assert aa or bb or cc
            disc=bb*bb-4*aa*cc
            if disc<0 or isqrt(disc)**2!=disc:continue
            for num,den in (((-cc,bb),) if not aa else ((-bb+isqrt(disc),2*aa),(-bb-isqrt(disc),2*aa))):
                if num*den*(num+den):
                    scale=gcd(num,den)*(1 if den>0 else -1);candidates.add((num//scale,den//scale))
        for a,b in candidates:
            tangents=[i for i,line in enumerate(lines) if not test(line,a,b)]
            for selected in combinations(sorted(edges+tangents),7):
                chosen=[idx for idx in selected if idx in edges];tag=len(chosen)
                if any(sum(k in incid[idx] for idx in chosen)<2 for k in range(4)):continue
                total[tag]+=1
                masks=[sum(1<<k for k in incid[idx]) if idx in chosen else 0 for idx in selected]
                c=-a-b
                for t in range(2,30):
                    point=(-(b*t+c),-t*(b*t+c),a*t);values=[dot(lines[idx],point) for idx in selected]
                    if all(values):break
                assert all(values)
                ok=True
                for length in (2,4,6):
                    for subset in combinations(range(7),length):
                        parity=0;val=1
                        for idx in subset:parity^=masks[idx];val*=values[idx]
                        if not parity and (val<0 or isqrt(val)**2!=val):ok=False;break
                    if not ok:break
                if ok:allowed[tag]+=1;examples.append((pts,a,b,selected))
    return total,allowed,examples


def pendant():
    grid=[(1,a,b) for a,b in product((-1,0,1),repeat=2)];count=allowed=0
    for tri in combinations(range(9),3):
        pts=[cross(grid[i],grid[j]) for i,j in combinations(tri,2)]
        if len(set(pts))<3:continue
        for edge in set(range(9))-set(tri):
            if sum(not dot(grid[edge],p) for p in pts)!=1:continue
            for tangents in combinations(sorted(set(range(9))-set(tri)-{edge}),3):
                if not dot(cross(grid[tangents[0]],grid[tangents[1]]),grid[tangents[2]]):continue
                count+=1
                if all(val>0 and isqrt(val)**2==val for i,j in combinations(tangents,2) for p in pts if (val:=dot(grid[i],p)*dot(grid[j],p))):allowed+=1
    return count,allowed


if __name__=='__main__':
    total,allowed,examples=census();print(total,allowed);print(examples[:1])
    print(pendant())
