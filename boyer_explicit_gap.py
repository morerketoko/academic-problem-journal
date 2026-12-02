from math import gcd
from sys import argv


def passes(cofactor, prime, index, gap):
    degree = (index-1)//(2*gap)
    scale = 4*cofactor**2 * (4*cofactor**8)**degree
    return prime**gap <= (131*scale**2)**32


def largest_gap(cofactor, prime, index):
    if cofactor < 1 or prime < 5 or prime % 4 != 1 or gcd(cofactor,prime) != 1 or index < 1:
        raise ValueError('positive cofactor and index, coprime split prime required')
    low, high = 0, index+1
    while high-low > 1:
        mid = (high+low)//2
        if passes(cofactor,prime,index,mid):
            low = mid
        else:
            high = mid
    return low


if __name__ == '__main__':
    print(largest_gap(*map(int,argv[1:])))
