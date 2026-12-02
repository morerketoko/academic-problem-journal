from math import isqrt


def primes(limit):
    return [prime for prime in range(3,limit+1,2) if all(prime%div for div in range(2,isqrt(prime)+1))]


def witness(prime,center,squares,missing,nonzero):
    allowed=squares-{0} if nonzero else squares
    for first in range(prime):
        if (center-first)%prime not in allowed or (missing!=0 and (center+first)%prime not in allowed):continue
        for second in range(prime):
            if (center-second)%prime not in allowed or (center+second)%prime not in allowed:continue
            if all((center+sign*offset)%prime in allowed for slot,offset in [(2,first+second),(3,first-second)] for sign in (-1,1) if (slot,sign)!=(missing,1)):
                return first,second
    return None


def check(limit=20000):
    exceptions={};checked=0
    for prime in primes(limit):
        squares={value*value%prime for value in range(prime)}
        center=next(value for value in range(1,prime) if value not in squares)
        states=[]
        for missing in (0,2):
            if witness(prime,center,squares,missing,True) is not None:states.append('unit');continue
            pair=witness(prime,center,squares,missing,False)
            if pair is None:states.append('none');continue
            first,second=pair
            entries=[(center+sign*offset)%prime for slot,offset in enumerate((first,second,first+second,first-second)) for sign in (-1,1) if (slot,sign)!=(missing,1)]
            assert entries.count(0)==1
            states.append('one-zero')
        if states!=['unit','unit']:exceptions[prime]=tuple(states)
        checked+=1
    return checked,exceptions


if __name__=='__main__':
    print(check())
