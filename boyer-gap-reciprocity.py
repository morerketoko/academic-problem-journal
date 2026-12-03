from math import gcd
from runpy import run_path


def jacobi(value, odd):
    value %= odd
    sign = 1
    while value:
        while not value % 2:
            value //= 2
            if odd % 8 in (3, 5):
                sign = -sign
        if value % 4 == odd % 4 == 3:
            sign = -sign
        value, odd = odd % value, value
    return sign if odd == 1 else 0


def sieve(forms):
    period = 840
    residues = set(range(1, period, 2))
    for modulus, projection in ((256, 8), (81, 3), (125, 5), (49, 7)):
        squares = {root**2 % modulus for root in range(modulus)}
        allowed = {p % projection for p in range(modulus) if gcd(p, modulus) == 1
                   and all((a*p*p+b*p+c) % modulus in squares for a,b,c in forms)}
        residues = {p for p in residues if p % projection in allowed}
    for h in range(1, 17):
        for k in range(-52, 53):
            if (h+k)%2 != 1 or gcd(h,k) != 1:
                continue
            for a,b,c in forms:
                value = a*k*k-b*h*k+c*h*h
                rest = abs(value)
                if not rest:
                    continue
                for prime in (2,3,5,7):
                    while rest % prime == 0:
                        rest //= prime
                if rest != 1:
                    continue
                residues = {p for p in residues if jacobi(value, (h*p+k)%period or period) != -1}
            if not residues:
                return []
    return sorted(residues)


if __name__ == '__main__':
    rows = run_path('boyer-gap-lift.py')['exact']()
    survivors = []
    for weight, forms in sorted((weight,tuple(sorted(forms))) for weight,forms in rows):
        if any(a in (3,10) for a,b,c in forms):
            continue
        classes = sieve(forms)
        print(weight, forms, classes)
        if classes:
            survivors.append(classes)
    assert len(survivors) == 12
    assert set().union(*survivors) == {1, 601, 839}
