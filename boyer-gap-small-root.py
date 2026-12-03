from math import gcd, isqrt
from runpy import run_path
from itertools import combinations


roots=run_path('boyer-gap-branches.py')['roots']


def branches(root, systems):
    for h, forms, extra in systems:
        slopes = [forms[j][1] for j in extra]
        if 0 in slopes or len(set(slopes)) != 5:
            continue
        for pivot in extra:
            intercept, slope = forms[pivot]
            polys = [(slope*(slope-v)*(6//h)**2,
                      slope*(slope*(k-12)+v*(12-intercept)),
                      slope*((slope-v)*h*h+v*root*root)) for k,v in forms]
            if len(set(polys)) != 9:
                continue
            yield slope, polys, [polys[j] for j in extra if j != pivot]


def check(root,systems):
    survivors = []
    for slope,polys,forms in branches(root,systems):
        modulus = 24*slope*slope
        if not any(gcd(t,modulus)==1 and all((a*t*t+b*t+c-slope*slope)%modulus==0
                   for a,b,c in polys) for t in range(modulus)):
            continue
        for mod in (64,81,25,49,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73):
            squares = {j*j%mod for j in range(mod)}
            if not any((mod>53 or gcd(t,mod)==1) and all((a*t*t+b*t+c)%mod in squares
                       for a,b,c in forms) for t in range(mod)):
                break
        else:
            survivors.append(forms)
    return survivors


def candidates(forms):
    for a,b,c in forms:
        if a<0:
            return range(54,2+abs(b)+isqrt(abs(c)))
    for reverse in (False,True):
        oriented=[tuple(reversed(f)) if reverse else f for f in forms]+[(0,0,1)]
        for (a,b,c),(aa,bb,cc) in combinations(oriented,2):
            if c<=0 or cc<=0 or isqrt(c*cc)**2!=c*cc: continue
            common=gcd(c,cc); n=isqrt(cc//common); m=isqrt(c//common)
            if not reverse and max(n,m)>=53: continue
            A,B=n*n*a-m*m*aa,n*n*b-m*m*bb
            if not (A or B): continue
            if reverse:
                limit=n*(abs(b)+(abs(a)+52)//53)//isqrt(c)+m*(abs(bb)+(abs(aa)+52)//53)//isqrt(cc)+2
            else:
                limit=n*(1+isqrt(abs(a)+abs(b)//53+abs(c)//2809+2))+m*(1+isqrt(abs(aa)+abs(bb)//53+abs(cc)//2809+2))
            result=set()
            for j in range(limit+1):
                coeff=(A*A-2*j*j*(n*n*a+m*m*aa)+j**4,2*A*B-2*j*j*(n*n*b+m*m*bb),B*B-2*j*j*(n*n*c+m*m*cc))
                if not any(coeff): break
                result.update(roots(*(reversed(coeff) if reverse else coeff)))
            else: return result
    return None


def cover(root,moduli,systems):
    rows=list(branches(root,systems)); counts=[len(rows)]
    for modulus in moduli:
        sq={j*j%modulus for j in range(modulus)}
        rows=[row for row in rows if any(all((a*t*t+b*t+c)%modulus in sq
              for a,b,c in row[2]) for t in range(1,modulus))]
        counts.append(len(rows))
    return counts


if __name__=='__main__':
    systems=run_path('boyer-prime-gap-sieve.py')['systems']()
    for root,moduli in [(19,(19,5,7)),(43,(43,5,7,37))]:
        trace=cover(root,moduli,systems)
        assert trace[0]==440 and trace[-1]==0
        print(root,moduli,trace)
    for root in range(1,48,2):
        if root%3==0: continue
        left=check(root,systems)
        unresolved=0; hits=set()
        for forms in left:
            values=candidates(forms)
            if values is None: unresolved+=1; continue
            for t in values:
                if t<=53 or any(t%d==0 for d in range(2,isqrt(t)+1)): continue
                if all((v:=a*t*t+b*t+c)>=0 and isqrt(v)**2==v for a,b,c in forms): hits.add(t)
        print(root,len(left),unresolved,sorted(hits),flush=True)
