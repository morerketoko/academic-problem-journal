import ast
import math
import subprocess
import sys
from fractions import Fraction


def rule(row, modulus):
    prime, projection, order, step, shift, allowed = row
    vertical = math.gcd(step, modulus)
    horizontal = math.gcd(order, modulus, shift * (modulus // vertical))
    period = modulus // vertical
    twist = shift * (pow(step // vertical, -1, period) if period > 1 else 0)
    residues = {(second % vertical, (first + second // vertical * twist) % horizontal) for first, second, _ in allowed}
    return vertical, horizontal, twist, residues


def run(gp, bound, levels):
    code = f'read("boyer_genus2_sieve.gp");forprime(p=3,{bound},if(p!=293,data(p,{levels[-1]})));\n'
    result = subprocess.run([gp, '-q', '-f', '-s', '268435456'], input=code, text=True, capture_output=True, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    rows = [ast.literal_eval(line) for line in result.stdout.splitlines() if line.strip()]
    old, alive = 1, [(0, 0)]
    for modulus in levels:
        assert modulus % old == 0
        rules = sorted((rule(row, modulus) for row in rows), key=lambda item: len(item[3]) / (item[0]*item[1]))
        rules = [item for item in rules if len(item[3]) < item[0]*item[1]]
        alive = [(a,b) for aa,bb in alive for a in range(aa,modulus,old) for b in range(bb,modulus,old) if all((b%v,(a+b//v*t)%u) in ok for v,u,t,ok in rules)]
        for a,b in ((1,0),(-1,0),(0,1),(0,-1)):
            assert (a%modulus,b%modulus) in alive
        print(modulus,len(alive),flush=True)
        old = modulus
    exact = [(p,o,r,l,{(a,b):v for a,b,v in allowed}) for p,h,o,r,l,allowed in rows if h==1 and modulus%o==0 and modulus%r==0 and (modulus//r*l)%o==0]
    det = math.prod(row[0] for row in exact)
    gap, exceptions = None, set()
    for a,b in alive:
        rem, base, infinity = 0,1,1
        for p,o,r,l,table in exact:
            residue = table[((a+b//r*l)%o,b%r)]
            if residue==p:
                infinity *= p
            else:
                rem += base*((residue-rem)*pow(base,-1,p)%p)
                base *= p
        vec, other = (base,0),(rem*infinity%base,infinity)
        while True:
            if sum(v*v for v in other)<sum(v*v for v in vec):
                vec,other=other,vec
            dot=sum(v*w for v,w in zip(vec,other)); norm=sum(v*v for v in vec)
            if 2*abs(dot)<=norm:
                break
            mult=(2*dot+norm)//(2*norm)
            other=tuple(w-mult*v for v,w in zip(vec,other))
        assert abs(vec[0]*other[1]-vec[1]*other[0])==det
        lower=(det+abs(vec[0])+abs(vec[1])-1)//(abs(vec[0])+abs(vec[1]))
        gap=min(gap,lower) if gap is not None else lower
        if vec[1]:
            t=Fraction(*vec)
            if all(s>=0 and math.isqrt(s.numerator)**2==s.numerator and math.isqrt(s.denominator)**2==s.denominator for s in (2-t*t,(3-t*t)**2+4*t*(2-t*t)*(t*t-1))):
                exceptions.add(t)
    print('exact primes:',[row[0] for row in exact],'height bound:',gap,'exceptions:',sorted(exceptions))


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),list(map(int,sys.argv[3:])))
