from collections import Counter
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
from runpy import run_path


base=run_path(str(Path(__file__).with_name('boyer-prime-gap-sieve.py')))


def branches():
    for h,forms,extra in base['systems']():
        pairs=[(i,j) for i,j in combinations(extra,2) if forms[i][1] and forms[i][1]==forms[j][1]]
        if not pairs:continue
        i,j=pairs[0]
        if forms[i][0]>forms[j][0]:i,j=j,i
        ki,s=forms[i];delta=forms[j][0]-ki;assert delta>0 and delta%4==0
        for hh in range(1,delta//4+1):
            if delta//4%hh:continue
            w=delta//4//hh;z=6//h
            coeff=[]
            for k,v in forms:
                coeff.append((s*(s*z*z+v*(w*w-z*z)),s*(s*(k-12)+v*(12-2*w*hh-ki)),s*(s*h*h+v*(hh*hh-h*h))))
            if len(set(coeff))<9:continue
            yield coeff,extra


def imposs(polys,mod):
    sq={n*n%mod for n in range(mod)}
    return not any(all((a*t*t+b*t+c)%mod in sq for a,b,c in polys) for t in range(mod) if gcd(t,mod)==1)


def roots(a,b,c):
    assert a or b or c
    if not a:return {-c//b} if b and c%b==0 else set()
    disc=b*b-4*a*c
    if disc<0 or isqrt(disc)**2!=disc:return set()
    return {v//(2*a) for v in (-b+isqrt(disc),-b-isqrt(disc)) if not v%(2*a)}


def divisors(n):return {q for j in range(1,isqrt(n)+1) if n%j==0 for q in (j,n//j)}


def sieve():
    hist=Counter();left=[];hits=set()
    for coeff,extra in branches():
        polys=tuple(sorted(set(coeff[i] for i in extra)));hist['branches']+=1
        for m in (64,27,25,49,11,13,17,19,23,29,31):
            if imposs(polys,m):hist['local']+=1;break
        else:
            candidates=None
            for a,b,c in polys:
                if a<0:
                    candidates=range(1,2+abs(b)+abs(c));break
                disc=b*b-4*a*c
                if a>0 and isqrt(a)**2==a and disc:
                    candidates=set()
                    for div in divisors(abs(disc)):
                        for f in (div,-div):
                            num=f+disc//f-2*b
                            if num%(4*a)==0:candidates.add(num//(4*a))
                    break
            if candidates is not None:hist['elementary']+=1
            else:
                other=[(a,b,c) for a,b,c in polys if not(a>0 and isqrt(a)**2==a and b*b==4*a*c)]
                for (a,b,c),(aa,bb,cc) in combinations(other,2):
                    if a!=aa or c!=cc:continue
                    delta=abs(b-bb);candidates=set()
                    for h in divisors(delta):
                        w=delta//h;candidates.update(roots(4*a-w*w,4*min(b,bb)+2*delta,4*c-h*h))
                    break
                if candidates is None:left.append(other);continue
                hist['second gap']+=1
            for p in candidates:
                if p<=31 or any(p%j==0 for j in range(2,isqrt(p)+1)):continue
                vals=[a*p*p+b*p+c for a,b,c in coeff]
                if len(set(vals))==9 and all(vals[j]>=0 and isqrt(vals[j])**2==vals[j] for j in extra):hits.add(p)
    triples={tuple(sorted(ps)) for ps in left}
    for ps in triples:
        even=[(a,c) for a,b,c in ps if not b];assert len(even)==2
        (a,c),(b,d)=even;assert a*b*c*d and a*d!=b*c
    print(hist,len(left),len(triples),sorted(hits));return triples


if __name__=='__main__':sieve()
