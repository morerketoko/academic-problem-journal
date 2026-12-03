from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
from runpy import run_path


old=run_path(str(Path(__file__).with_name('boyer-gap-branches.py')))


@lru_cache(None)
def residues(poly,mod):
    a,b,c=poly;squares={j*j%mod for j in range(mod)}
    return sum(1<<j for j in range(mod) if gcd(j,mod)==1 and (a*j*j+b*j+c)%mod in squares)


def search():
    count=Counter();examples=[]
    for h,forms,extra in old['base']['systems']():
        slopes=[forms[j][1] for j in extra]
        if 0 in slopes or len(set(slopes))<5:continue
        z=6//h
        for pivot in extra:
            ki,s=forms[pivot]
            for w in range(1,41):
                polys=[(s*(s*z*z+v*(w*w-z*z)),s*(s*(k-12)+v*(12-ki)),s*(s-v)*h*h) for k,v in forms]
                if len(set(polys))!=9:continue
                required=[polys[j] for j in extra if j!=pivot];count['examined']+=1
                for mod in (64,27,25,49,11,13,17,19,23,29,31,37,41,43,47,53):
                    mask=(1<<mod)-1
                    for f in required:mask &= residues(f,mod)
                    if not mask:break
                else:examples.append((h,tuple(extra),pivot,w,required));continue
                count['local']+=1
    print(count,len(examples));return examples


def exact():
    hist=Counter();left=[];hits=set()
    for h,extra,pivot,w,fs in search():
        candidates=None
        for a,b,c in fs:
            disc=b*b-4*a*c
            if a<0:candidates=range(1,abs(b)+abs(c)+2);break
            if a>0 and isqrt(a)**2==a and disc:
                candidates=set()
                for div in old['divisors'](abs(disc)):
                    for f in (div,-div):
                        num=f+disc//f-2*b
                        if num%(4*a)==0:candidates.add(num//(4*a))
                break
        if candidates is not None:hist['elementary']+=1
        else:
            for (a,b,c),(aa,bb,cc) in combinations(fs+[(0,0,1)],2):
                if c*cc<=0 or isqrt(c*cc)**2!=c*cc or (a*cc,b*cc)==(aa*c,bb*c):continue
                common=gcd(c,cc);n=isqrt(abs(cc)//common);m=isqrt(abs(c)//common)
                assert n*n*c==m*m*cc and max(n,m)<53
                A,B=n*n*a-m*m*aa,n*n*b-m*m*bb
                limit=n*(1+isqrt(abs(a)+abs(b)+abs(c)))+m*(1+isqrt(abs(aa)+abs(bb)+abs(cc)))
                cand=set()
                for j in range(limit+1):
                    co=(A*A-2*j*j*(n*n*a+m*m*aa)+j**4,2*A*B-2*j*j*(n*n*b+m*m*bb),B*B-2*j*j*(n*n*c+m*m*cc))
                    if not any(co):break
                    cand.update(old['roots'](*co))
                else:candidates=cand;break
            if candidates is None:left.append((w,tuple(fs)));continue
            hist['congruence']+=1
        for p in candidates:
            if p>53 and all(p%j for j in range(2,isqrt(p)+1)) and all((k:=a*p*p+b*p+c)>=0 and isqrt(k)**2==k for a,b,c in fs):hits.add(p)
    for _,fs in left:
        def simple(pair):
            (a,b,c),(d,e,f)=pair
            resultant=(a*f-c*d)**2-(a*e-b*d)*(b*f-c*e)
            return a*d*(b*b-4*a*c)*(e*e-4*d*f)*resultant!=0
        assert any(simple(pair) for pair in combinations(fs,2))
    print(hist,len(left),sorted({w for w,_ in left}),sorted(hits));return left


if __name__=='__main__':exact()
