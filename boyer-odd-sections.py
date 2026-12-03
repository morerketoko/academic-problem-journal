from collections import Counter
from itertools import combinations,combinations_with_replacement,product,permutations
from fractions import Fraction
from functools import lru_cache
from functools import reduce
from operator import xor
from runpy import run_path


helpers=run_path('boyer-line-sections.py');cross=helpers['cross'];norm=helpers['norm'];square=helpers['square']
grid=tuple((1,i,j) for i,j in product((-1,0,1),repeat=2))


def masks(forms):
    rows={1<<i:None for i in range(7)}
    for i,j in combinations(range(7),2):
        point=norm(cross(forms[i],forms[j]));mask=(1<<i)|(1<<j);rows[mask]=point
        for k in range(j+1,7):
            if not sum(a*b for a,b in zip(point,forms[k])):rows[mask|(1<<k)]=point
    return rows


def real_order(forms,rows,profile):
    counts=Counter(profile);keys=tuple(counts)
    for nums in product(*(range(counts[r]%2,counts[r]+1,2) for r in keys)):
        entries=[r for r,k in zip(keys,nums) for _ in range(k)]
        for order in set(permutations(entries)):
            state=0
            for r in order:
                point=rows[r]
                if point is not None:
                    signs={((sum(a*b for a,b in zip(point,f))>0)^(state>>i&1)) for i,f in enumerate(forms) if sum(a*b for a,b in zip(point,f))}
                    if len(signs)>1:break
                state^=r
            else:return True
    return False


@lru_cache(None)
def singleton_masks(forms,index,prime):
    squares={i*i%prime for i in range(prime)};_,a,b=forms[index];result=set()
    for x,y in [(1,j) for j in range(prime)]+[(0,1)]:
        vals=[((i-a)*x+(j-b)*y)%prime for _,i,j in forms]
        zero=sum((v==0)<<k for k,v in enumerate(vals));negative=sum((v not in squares)<<k for k,v in enumerate(vals))
        result.add((zero,negative))
    return result


def run():
    hist=Counter();surv=[]
    for forms in combinations(grid,7):
        rows=masks(forms); keys=sorted(rows)
        for n in (3,4):
            for short in combinations_with_replacement(keys,n-1):
                last=reduce(xor,short,127)
                if last<short[-1] or last not in rows:continue
                profile=short+(last,);hist[n,'all']+=1
                relations=[m for m in range(1,128) if not m.bit_count()%2 and not any((m&r).bit_count()%2 for r in profile)]
                failed=False
                for r in set(profile):
                    p=rows[r]
                    if p is None or profile.count(r)!=1:continue
                    vals=[sum(a*b for a,b in zip(p,f)) for f in forms]
                    for m in relations:
                        v=1
                        for j in range(7):
                            if m>>j&1:v*=vals[j]
                        if v and not square(Fraction(v)):failed=True;break
                    if failed:break
                if not failed:
                    hist[n,'arithmetic']+=1
                    if not real_order(forms,rows,profile):continue
                    for r in set(profile):
                        if rows[r] is not None or profile.count(r)!=1:continue
                        for prime in (3,5,7,11,13,17,19,23,29,31):
                            if not any(all(m&z or (m&v).bit_count()%2==0 for m in relations) for z,v in singleton_masks(forms,r.bit_length()-1,prime)):
                                failed=True;break
                        if failed:break
                    if not failed:
                        hist[n,'left']+=1
                        needs=[]
                        for p in set(rows.values())-{None}:
                            mask=sum(1<<i for i,f in enumerate(forms) if not sum(a*b for a,b in zip(p,f)))
                            degree=1+sum(not (m & ~mask) for m in relations)
                            if degree>=4:failed=True;break
                            if degree==2 and sum(rows[r]==p for r in profile)>=2:failed=True;break
                            if degree==2:
                                known=[r for r in profile if rows[r]==p]
                                if known and (mask^known[0]).bit_count()>1:failed=True;break
                                if not known:needs.append([j for j,r in enumerate(profile) if rows[r] is None and mask&r and (mask^r).bit_count()<=1])
                        if not failed and any(len(set(assign))==len(assign) for assign in product(*needs)):
                            hist[n,'cubic']+=1;surv.append((forms,profile))
    assert (hist[3,'all'],hist[4,'all'],hist[3,'arithmetic'],hist[4,'arithmetic'],hist[3,'cubic'],hist[4,'cubic'])==(386,7674,74,420,0,180)
    print(sorted(hist.items()));return surv


def determinant(a,b,c):return sum(x*y for x,y in zip(cross(a,b),c))


def critical(forms,profile):
    pairings=[tuple(i for i in range(7) if r>>i&1) for r in profile if r.bit_count()==2]
    assert len(pairings)==3
    nodes=[norm(cross(forms[i],forms[j])) for i,j in pairings];line=norm(cross(nodes[0],nodes[1]));assert determinant(*nodes)==0 and line
    aff=[]
    for k,(i,j) in enumerate(pairings):
        node=nodes[(k+1)%3];first,second=forms[i],forms[j];a=sum(x*y for x,y in zip(first,node));b=sum(x*y for x,y in zip(second,node));assert a*b
        dif=tuple(b*x-a*y for x,y in zip(first,second));col=next(h for h in range(3) if line[h]);scale=Fraction(dif[col],line[col]);assert all(v==scale*l for v,l in zip(dif,line))
        aff.append(tuple((b*x+a*y)/scale for x,y in zip(first,second)))
    a,b,c=[determinant(aff[(i+1)%3],aff[(i+2)%3],line) for i in range(3)];constant=determinant(*aff);assert a*b*c
    test=(a*b/c+b*c/a+c*a/b)/2
    if constant not in (test,-test):return []
    from sympy import Matrix, Poly, cancel, symbols
    t=symbols('t');inverse=Matrix([aff[0],aff[1],line]).inv();out=[]
    singleton=next(i for i in range(7) if 1<<i in profile)
    for sign in (-1,1):
        if constant!=sign*test:continue
        multipliers=(sign*b/c,sign*c/a,sign*a/b);us=(t,1/(1-t),(t-1)/t)
        values=[(s*u+1/(s*u))/2 for s,u in zip(multipliers,us)]
        pt=inverse*Matrix([values[0],values[1],1]);assert cancel(sum(z*y for z,y in zip(aff[2],pt))-values[2])==0
        seven=[Poly(cancel(t*(t-1)*sum(z*y for z,y in zip(f,pt))),t) for f in forms]
        assert all(not p.is_zero and p.degree()<=3 for p in seven)
        pol=seven[singleton];branches=(3-pol.degree())%2+sum(h.degree() for h,e in pol.factor_list()[1] if e%2)
        out.append(branches)
    return out


if __name__=='__main__':
    left=run();result=Counter(n for f,p in left for n in critical(f,p));assert result=={3:24};print('seventh line:',result)
