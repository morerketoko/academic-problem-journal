from functools import cache
from itertools import combinations
from math import isqrt

from sympy import factorint, sqrt_mod


def mix(left, right, aa, bb):
    return tuple(aa * real + bb * imag for real, imag in zip(left, right))


def multiply(left, right):
    real, imag = left
    other, cross = right
    return real * other - imag * cross, real * cross + imag * other


def norm(pair):
    return sum(part * part for part in pair)


def divide(value, divisor):
    den = norm(divisor)
    coord = multiply(value, (divisor[0], -divisor[1]))
    if any(part % den for part in coord):
        return None
    return tuple(part // den for part in coord)


@cache
def factors_above(prime):
    if prime == 2:
        return [(1, 1)]
    if prime % 4 == 3:
        return [(prime, 0)]
    for coord in range(1, isqrt(prime) + 1):
        other = isqrt(prime - coord * coord)
        if other * other + coord * coord == prime:
            return [(coord, other), (coord, -other)]
    raise AssertionError(prime)


@cache
def squareclass(value):
    out = set()
    for prime in factorint(norm(value)):
        for divisor in factors_above(int(prime)):
            while (quotient := divide(value, divisor)) is not None:
                out ^= {divisor}
                value = quotient
    assert norm(value) == 1
    return frozenset(out ^ ({(0, 1)} if value[1] else set()))


def model():
    powers = [(625, 0), (-175, 600), (-527, -336)]
    phase = {idx: (powers[abs(idx)][0], powers[abs(idx)][1] * (-1 if idx < 0 else 1)) for idx in range(-2, 3)}
    slots = {(0, 0)} | {mix(unit, unit, sign * 4, 0) for unit in phase.values() for sign in (-1, 1)}
    layouts = []
    for aa, bb in combinations(phase, 2):
        if max(abs(aa), abs(bb)) < 2:
            continue
        left, right = phase[aa], phase[bb]
        for scale in (4, 2):
            layouts.append((mix(left, right, scale, scale), mix(left, right, scale, -scale)))
        for one, two in [(left, right), (right, left)]:
            for sign in (-4, 4):
                layouts.append((mix(one, two, 4, sign), mix(one, two, 8, sign)))
    assert len(layouts) == 42
    return layouts, slots


def witness(prime):
    layouts, slots = model()
    for root in sqrt_mod(-1, prime, all_roots=True):
        def residue(value):
            return (value[0] + root * value[1]) % prime
        full = {residue(slot) for slot in slots}
        for pair in layouts:
            vals = [residue(value) for value in pair]
            if any(val in full for val in vals) or all(pow(val, (prime - 1)//2, prime) != prime-1 for val in vals):
                return False
    return prime % 4 == 1


def density():
    layouts, slots = model()
    assert all(value not in slots for pair in layouts for value in pair)
    classes = {value: squareclass(value) for pair in layouts for value in pair}
    symbols = sorted(set().union(*classes.values()))
    basis, forms = {}, {}
    for value, factors in classes.items():
        raw = sum(1 << symbols.index(item) for item in factors)
        coord = 0
        while raw:
            pivot = raw.bit_length()
            if pivot not in basis:
                bit = 1 << len(basis)
                basis[pivot] = raw, bit
                coord ^= bit
                break
            row, bit = basis[pivot]
            raw ^= row
            coord ^= bit
        forms[value] = coord
    rank = len(basis)
    clauses = set(tuple(sorted(forms[value] for value in pair)) for pair in layouts)
    print('rank, distinct clauses:', rank, len(clauses), flush=True)
    assert rank <= 26
    length = 1 << rank
    allbits = (1 << length) - 1
    variables = [allbits // ((1 << (1 << idx)) + 1) << (1 << idx) for idx in range(rank)]
    @cache
    def truth(form):
        return truth(form & (form - 1)) ^ variables[(form & -form).bit_length()-1] if form else 0
    valid = allbits
    for first, second in clauses:
        valid &= truth(first) | truth(second)
    return valid.bit_count(), length


if __name__ == '__main__':
    print('569 witness:', witness(569))
    print('excluded characters / total:', density())
