from fractions import Fraction
from math import gcd, isqrt


def valuation(value):
    assert value and value.denominator % 2
    numerator = abs(value.numerator)
    return (numerator & -numerator).bit_length() - 1


def check(first, second, real, imag):
    other = real * first - imag * second
    last = imag * first + real * second
    initial = Fraction(first**2 - second**2, 2)
    terminal = (other**2 - last**2) / 2
    if initial == terminal or initial == -terminal:
        return 0
    offsets = sorted(valuation((terminal + sign * initial) / 2) for sign in (-1, 1))
    norm = first**2 + second**2
    alt_real = (other * first - last * second) / norm
    alt_imag = (last * first + other * second) / norm
    phase_vals = sorted(max(valuation(part) for part in phase) for phase in ((real, imag), (alt_real, alt_imag)))
    assert offsets == phase_vals
    return 1


def audit():
    checked = 0
    for den in range(2, 326):
        for num in range(1, den):
            imag = isqrt(den**2 - num**2)
            if imag**2 + num**2 != den**2 or gcd(num, den) != 1:
                continue
            assert (max(valuation(Fraction(num, den)), valuation(Fraction(imag, den))) >= 3) == (den % 8 == 1)
            for first in range(1, 16, 2):
                for second in range(1, 16, 2):
                    checked += check(first, second, Fraction(num, den), Fraction(imag, den))
    print('nondegenerate phase checks:', checked)


if __name__ == '__main__':
    audit()
