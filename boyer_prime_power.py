from math import isqrt
from sys import argv

from boyer_gaussian import mul, square
from boyer_search import parameters


def split_primes(bound):
    sieve = bytearray([1])*(bound+1)
    for prime in range(2,isqrt(bound)+1):
        if sieve[prime]:
            sieve[prime*prime::prime] = bytes((bound-prime*prime)//prime+1)
    for real in range(1,isqrt(bound)+1):
        for imag in range(1,real):
            prime = real**2+imag**2
            if prime <= bound and sieve[prime]:
                yield prime,(real,imag)


def run(bound, powers):
    primes = centers = scans = audits = 0
    hits = set()
    for prime, gaussian in split_primes(bound):
        primes += 1
        rotation = mul(gaussian,gaussian)
        root = (1,1)
        center = 1
        full = set()
        for _ in range(powers//2):
            centers += 1
            root = mul(root,rotation)
            center *= prime**2
            special = abs(center-root[0]**2)
            assert special%prime and root[0]**2+root[1]**2 == 2*center
            full = {offset*prime**2 for offset in full} | {special}
            if center <= 300000:
                direct = {center-low**2 for low in range(isqrt(center)) if square(2*center-low**2)}
                assert full == direct
                audits += 1
            if special%24:
                continue
            for other in full-{special}:
                if other%24:
                    continue
                for left,right in parameters(special,other):
                    large,small = sorted((left,right),reverse=True)
                    if not small or large in (small,2*small) or large%24 or small%24:
                        continue
                    scans += 1
                    missing = [diff for diff in (large,small,large+small,large-small) if diff not in full]
                    if 9-2*len(missing)+sum(square(center+diff) or square(center-diff) for diff in missing) >= 7:
                        hits.add((center,large,small))
    print('primes',primes,'square centers',centers,'candidate visits',scans,'direct audits',audits,'hits',sorted(hits))


if __name__ == '__main__':
    run(*(map(int,argv[1:]) if len(argv)>1 else (20000,32)))
