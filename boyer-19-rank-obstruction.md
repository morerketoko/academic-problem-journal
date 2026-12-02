# The six pairwise elliptic curves in the normalized 19:11 chart have rank at least two

Write K=Q(sqrt(2)) and take the three monic quadratic factors in `boyer-19-joint-cover.md`. Any putative normalized solution lands on each quartic `s²=gi*gj` and `s²=gi*conj(gj)`: both gj and its conjugate are squares. Up to conjugating the entire equation these are six pairwise models. **None meets the strict rank < [K:Q] hypothesis for ordinary elliptic Chabauty.** This is a certified lower bound on each Mordell–Weil rank, not a failure to find a sufficiently good upper bound. It says nothing against using a different cover or the three conditions jointly.

For a monic quartic with lower coefficients b,c,d,e, the script uses the model `Y²=X³+cX²+(bd-4e)X+d²+e(b²-4c)` and `X=2(s+t²)+bt`. Candidate points include the finite Jacobian image of the other infinity and small quadratic-field values of t. Each point is checked exactly on the elliptic curve. The bounded search only supplies witnesses; the resulting rank bound is unconditional on any search completeness.

For good split primes p, specify the reduction of sqrt(2) by u. When 5 divides the reduced group order N exactly once, multiplication by N/5 and discrete logarithm in the resulting order-five subgroup give a linear map E(K)/5E(K) to F5. Two independent rows of point evaluations prove the quotient has dimension at least two. A separate good reduction in characteristic different from five has order prime to five, so the rational torsion contributes no dimension. Thus the free rank is at least two. The embeddings over the same rational prime are distinct legitimate reductions.

|pair|conjugate second?|independent reductions (p,u)|no 5-torsion prime|
|---|---|---|---|
|8,11|no|(23,5),(31,8)|271|
|8,11|yes|(23,18),(31,23)|271|
|8,30|either|(17,6),(17,11)|281|
|11,30|either|(47,7),(47,40)|281|

Run `read("boyer_19_rank_witness.gp");certify19ranks()` in PARI/GP. No ratio or layout is excluded by these rank bounds. The remaining joint square tests, in particular the fourth rational quartic F(-19), are not replaced by any one pairwise quotient.
