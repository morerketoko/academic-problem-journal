# Seven-square search on a common root lattice

Status: bounded exclusion, not a solution of Boyer's open problem.

For distinct signed integer roots define their normalized span as their range divided by the gcd of their differences. The origin and the common step are unrestricted. A rational common scaling of the roots preserves this invariant. For every square cell one may choose either sign independently.

## Reproducible calculation

From this directory run `python -B boyer-root-lattice.py 128` with NumPy. The output is:

```
144512 378 54488266 62 [(180625, 41496, 138600)]
```

For four roots, translate the sorted offsets to `(0,u,v,H)`, divide out the common step, and use simultaneous negation to impose `u <= H-v`. Omit `(0,1,3,4)`. The counts are normalized shapes, ordered placements modulo the eight signed coordinate permutations of the parameter grid, placements with nonzero denominator, and accepted representations before deduplication. All 62 represent the same primitive center and unordered absolute slopes, those of Bremner. The grid coordinates index the affine forms, not physical rows and columns.

For placement at four grid points let `w` be the alternating vector of three-point area minors. Their affine cell values satisfy the relation with coefficients `w`. Writing the signed roots as `g*(R+z)` therefore gives `den*R=num`, where `den=2*sum(w*z)` and `num=-sum(w*z*z)`. The program explicitly checks that no retained shape and placement has both zero. For nonzero denominator, three noncollinear anchors determine the entire grid. Clearing the denominator and the anchor area by square factors preserves square status; the five other cells must contain at least three squares. Reject repeated cells before recording the primitive class.

All areas have absolute value at most 4. Thus `abs(num)<=16*H^2`, `abs(den)<=32*H` and the squared anchors are at most `(48*H^2)^2`. Every interpolation coefficient is a product of two areas, so every cell and partial dot product is bounded in magnitude by `48*(48*128^2)^2 < 3*10^13`. The rounded floating square root is only a trial: exact integer strict-neighbor inequalities are asserted on every nonnegative input and exact equality decides squareness. Negative cells never count. Accepted cases are checked again with integer `isqrt`.

## Consequences for any inequivalent solution

* Every four signed roots of normalized span at most 128 must be proportional in their successive gaps to `(1,2,1)`.
* Every five signed roots have normalized span at least 129. Otherwise both overlapping consecutive quadruples fit within 128 common steps (renormalizing a subset only reduces its span). Their gaps would be `(d,2d,d)` and `(e,2e,e)`, forcing `2d=e` and `d=2e`, impossible.
* Every seven signed roots have normalized span at least 133. Measure in their common steps and split at the fourth root. If either half is at least 129 steps, the other half is at least 4: a shorter half would have to be exceptional, whose span is at least 4. If both halves are at most 128, their gaps are `(d,2d,d,e,2e,e)`. The second through fifth roots have gaps `(2d,d,e)` and the third through sixth have `(d,e,2e)`; neither triple is exceptional. Their spans `3d+e` and `d+3e` must each exceed 128. Their sum is the entire span, hence at least 258 in this case.

This leaves both large-span configurations and the exceptional four-root family; no implication of global uniqueness follows.
