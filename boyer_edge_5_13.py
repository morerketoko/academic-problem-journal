from math import isqrt
from sys import argv


def power(base, exponent):
    real, imag = 1, 0
    first, second = base
    while exponent:
        if exponent%2:
            real, imag = real*first-imag*second, real*second+imag*first
        first, second = first*first-second*second, 2*first*second
        exponent //= 2
    return real, imag


def unit(value, prime):
    exponent = 0
    while value%prime==0:
        value //= prime
        exponent += 1
    return exponent,value%prime


def digits(first, second):
    if first%3:
        return False
    for value, prime, center_order in ((first//3,13,2*second),(second,5,2*first)):
        order, digit = unit(value,prime)
        if 1+order<center_order and (order%2==0 or pow(digit,(prime-1)//2,prime)!=prime-1):
            return False
    return True


def counts(first, second):
    real, imag = power((-7,24),first)
    other, sine = power((-119,120),second)
    center = (5**first*13**second)**2
    return tuple(sum(isqrt(center+sign*offset)**2==center+sign*offset for sign in (1,-1)) for offset in (real*sine,imag*other))


def scan(bound):
    eligible = 0; hits = []
    for first in range(39,bound+1,39):
        for second in range(5,bound+1,5):
            if digits(first,second):
                eligible += 1
                if min(counts(first,second)):
                    hits.append((first,second))
    return eligible,hits


if __name__=='__main__':
    for first in range(1,86):
        real,imag = power((-7,24),first)
        assert (imag%13==0)==(first%3==0)
        if first%3==0:
            exp,digit=unit(first//3,13); actual,lead=unit(imag,13)
            assert actual==1+exp and pow(lead*digit,6,13)==1
        for second in range(1,18):
            other,sine=power((-119,120),second)
            exp,digit=unit(second,5); actual,lead=unit(sine,5)
            assert actual==1+exp and pow(lead*digit,2,5)==1
            if not digits(first,second):
                assert not min(counts(first,second))
    print(scan(int(argv[1]) if len(argv)>1 else 500))
