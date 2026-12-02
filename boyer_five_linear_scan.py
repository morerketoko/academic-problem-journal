import math
import sys


CASES = [(-1,-1,-10), (-1,1,35), (0,-1,10), (0,1,15), (1,-1,70), (1,1,-5)]


def scan(bound, case):
    sign, twist, last = case
    off, lead, const, beta = {-1:(26,13,198,1), 0:(6,1,66,5), 1:(-54,3,-22,-1)}[sign]
    def values(num,den):
        top, bottom = num*num, den*den
        return (5*(top+11*twist*bottom), 5*twist*(top+36*twist*bottom), last*(top+off*twist*bottom), beta*twist*last*(lead*top+const*twist*bottom))
    full = (1<<(bound+1))-2
    tables = []
    for prime in (17,19,23,29,31,37,41,43,47,53,59,61,67):
        squares = {value*value%prime for value in range(prime)}
        repeat = ((1<<(((bound+prime)//prime)*prime))-1)//((1<<prime)-1)
        rows = []
        for den in range(prime):
            bits = sum(1<<num for num in range(prime) if (den or num) and all(value%prime in squares for value in values(num,den)))
            rows.append(bits*repeat & full)
        tables.append((prime,rows))
    checked, hits = 0, []
    for den in range(1,bound+1):
        bits = full
        for prime,rows in tables:
            bits &= rows[den%prime]
            if not bits:
                break
        while bits:
            bit = bits & -bits
            bits ^= bit
            num = bit.bit_length()-1
            if math.gcd(num,den)==1:
                checked += 1
                if all(value>=0 and math.isqrt(value)**2==value for value in values(num,den)):
                    hits.append((num,den))
    return checked,hits


if __name__=='__main__':
    for case in CASES:
        print(case,scan(int(sys.argv[1]),case),flush=True)
