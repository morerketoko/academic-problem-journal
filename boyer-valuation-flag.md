# Odd-prime valuation flag and a geometric-progression obstruction

These necessary conditions have no bound on the center, slopes, or roots. Write a magic square's nine values in parameter coordinates as `A(i,j)=c+i*s+j*t`, for `i,j` in `{-1,0,1}`. Consider any subset of square-valued cells. For an odd prime p put `v=v_p(A)` and assign infinity to zero. Finite levels are even.

**Flag.** Apart from the minimum level, the selected cells lie on a single straight line in parameter coordinates (at most three points). There are at most three levels in total; if there are three, the highest occurs only once.

Proof: let m be the minimum finite level. Every higher value is divisible by `p^(m+2)`. Three noncollinear higher points would determine every grid value by affine interpolation with integer numerators and denominator their signed double area D, `1 <= |D| <= 4`. For odd p, `v_p(D) <= 1`. This would make even the minimum divisible by `p^(m+1)`. Thus the higher points are collinear. If there are three higher points, they are equally spaced, and their values in order satisfy `x-2*y+z=0`. Since 2 is an odd-prime unit, their minimum valuation cannot occur exactly once. This proves both assertions, including the case where the highest cell is zero. With seven squares at least four therefore share the minimum at *every* odd prime.

**Corollary.** Four nonzero square roots in distinct cells cannot have magnitudes `h*r^e` for four distinct integer exponents and a common rational ratio `r>1`, even if the exponents are arbitrarily far apart. Here h is nonzero rational. Any odd prime dividing the numerator or denominator of r would give four distinct levels; thus r must be a power of 2.

For the power-of-two case take the signed area minors of the four points and divide by their gcd to obtain a primitive integer relation w; it has sum zero and annihilates the values. Discard zero coefficients. The relation would give `P(4)=0`, with distinct nonnegative exponents after shifting, nonzero constant term and coefficients bounded in magnitude by 4. The constant must be a multiple of 4. Only one coefficient can have magnitude 4: this follows by checking the 126 four-point subsets with the code below. Let n be the degree. All intermediate digits have magnitude at most 3, so the total magnitude below degree n is at most `4+3*(4+...+4^(n-1))=4^n` (empty sum for n=1). Cancellation demands equality, a leading coefficient of magnitude 1, and all lower nonzero coefficients opposite in sign to the leading one. This contradicts `P(1)=0`, since the constant alone has magnitude 4. This is a restriction on possible new solutions, not a global nonexistence proof.

Reproduce the sole finite geometry check from the repository root:

```python
from itertools import combinations
from math import gcd
from runpy import run_path

model = run_path('boyer-root-four.py')
placements = list(combinations(model['grid'], 4))
assert len(placements) == 126
for points in placements:
    minors = model['relation'](points)
    digits = [abs(value) // gcd(*minors) for value in minors]
    assert max(digits) <= 4 and digits.count(4) <= 1
```
