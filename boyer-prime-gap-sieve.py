from functools import lru_cache
from itertools import combinations,product
from math import gcd
from pathlib import Path
from runpy import run_path

base=run_path(str(Path(__file__).with_name('boyer-fixed-square-gap.py')));grid=base['GRID']


def systems():
    out=[]
    for h in (1,2,3,6):
        for u,v in base['PLACES']:
            dx,dy=v[0]-u[0],v[1]-u[1];g=gcd(dx,dy)
            a,b=(24//dx,0) if dx else (0,24//dy);sa,sb=dy//g,-dx//g
            js=[j for j,pt in enumerate(grid) if pt not in (u,v)]
            forms=[((i-u[0])*a+(j-u[1])*b,(i-u[0])*sa+(j-u[1])*sb) for i,j in grid]
            for extra in combinations(js,5):out.append((h,forms,extra))
    return out


def possible(state,res,mod):
    h,forms,extra=state;bits=(1<<mod)-1;low=((6//h)*res-h)**2
    for j in extra:
        k,s=forms[j];bits &= mask(mod,s,(low+k*res)%mod)
        if not bits:return False
    return True


@lru_cache(None)
def mask(mod,s,offset):
    squares={t*t%mod for t in range(mod)}
    return sum(1<<t for t in range(mod) if (offset+s*t)%mod in squares)


def sieve():
    states=systems();mods=(25,49,11);tables=[]
    for mod in mods:
        tables.append({res:sum(1<<j for j,st in enumerate(states) if possible(st,res,mod)) for res in range(1,mod) if gcd(res,mod)==1})
    excluded=sum(not (tables[0][a]&tables[1][b]&tables[2][c]) for a,b,c in product(*tables));active=(1<<len(states))-1
    counts=[]
    for table,mod in zip(tables,mods):
        active &= table[4657%mod];counts.append(active.bit_count())
    assert counts[-1]==0
    print(len(states),counts,excluded,20*42*10)


if __name__=='__main__':sieve()
