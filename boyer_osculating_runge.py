import math
import subprocess
import sys

from boyer_osculating_scan import form


def horner(coeff, value):
    result = 0
    for term in coeff:
        result = result*value+term
    return result


def data():
    return [([1,0,-5,16,11,32,-127],216), ([1,0,11,-48,-5,544,-1151],1784),
            ([1,0,6,-32,-49,992,-1900,-9184,49103,40992,-1179642,2760704,18104321],22147219)]


def residues(prime, kind, coeff):
    roots = {value*value%prime:value for value in range(prime)}
    allowed = {0}
    for value in range(prime):
        first, second = form(value,1)%prime, form(-1,value)%prime
        if first in roots and second in roots:
            root = (roots[first], roots[second], roots[first]*roots[second])[kind]
            center = horner(coeff,value)
            allowed.update((2*(sign*root-center))%prime for sign in (-1,1))
    return allowed


def sieve(kind, coeff, size):
    bound = 2*size
    width = 2*bound+1
    bits = (1<<width)-1
    primes = [p for p in range(3,350,2) if all(p%j for j in range(2,math.isqrt(p)+1))]
    tables = [(p,residues(p,kind,coeff)) for p in primes]
    for prime, table in sorted(tables,key=lambda row:len(row[1])/row[0]):
        if bits.bit_count()<2000:
            break
        pattern = sum(1<<((value+bound)%prime) for value in table)
        repeat = ((1<<(((width+prime-1)//prime)*prime))-1)//((1<<prime)-1)
        bits &= pattern*repeat
    raw = bits.to_bytes((width+7)//8,'little')
    remaining = []
    for bytepos, byte in enumerate(raw):
        while byte:
            bit=byte&-byte
            byte^=bit
            value=8*bytepos+bit.bit_length()-1-bound
            if all(value%prime in table for prime,table in tables):
                remaining.append(value)
    return remaining


def run(gp):
    lines=['read("boyer_osculating.gp");','f=endpoint(x);g=x^12*endpoint(-1/x);']
    for kind,(coeff,bound) in enumerate(data()):
        keys=sieve(kind,coeff,bound)
        print('class',kind,'keys',keys,flush=True)
        lines.append(f'h=[f,g,f*g][{kind+1}];s=Pol({coeff});if(poldegree(h-s^2)>=poldegree(s)||sum(j=0,poldegree(s),abs(polcoef(s,j)))+sqrtint(sum(j=0,poldegree(h),abs(polcoef(h,j))))+1!={bound},error("polynomial certificate"));foreach({keys},k,my(rs=nfroots(,4*h-(2*s+k)^2));foreach(rs,t,if(abs(t)<=1&&issquare(subst(f,x,t))&&issquare(subst(g,x,t)),print([k,t]))));')
    result=subprocess.run([gp,'-q','-f'],input='\n'.join(lines)+'\n',capture_output=True,text=True,check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    print(result.stdout.strip())


if __name__=='__main__':
    run(sys.argv[1])
