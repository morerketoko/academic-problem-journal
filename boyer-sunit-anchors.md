# Three anchors supported on two small primes

Divide the magnitudes of three nonzero square roots by their joint gcd. Suppose the resulting three integers divide `p^4 q^4`, for a pair of distinct primes between 5 and 43 inclusive. The bound is on the relative factors, not on the actual roots, center or slopes.

Noncollinear anchors: no nine-distinct seven-square grid qualifies. Exhausting the 66 prime pairs gives 37,560 distinct ascending primitive triples. For each, all 57 ordered noncollinear placements modulo grid symmetries are tested (2,140,920 interpolations). For determinant D the entire interpolated grid is multiplied by D squared, so integer square testing is equivalent to rational square testing before clearing denominators. Two nonsquares are allowed; negativity counts as nonsquare. Repeated cells never qualify.

Collinear anchors: three collinear points in this grid are equally spaced, so the squared anchors must form an arithmetic progression. Exactly two triples survive: `(1,5,7)` and `(1,29,41)`. In each case only, a separate finite extension search places a fourth square off the line; its root relative to the joint anchor gcd is `n/d`, with `0 <= n <= 512`, `1 <= d <= 32`, in lowest terms. Neither line extends in this window. Fourth roots outside the window remain open. In particular this is not an unconditional exclusion of either line.

Run `python -B boyer-sunit-anchors.py`. Positive controls reconstruct Bremner independently with three noncollinear anchors and with three collinear anchors plus a fourth. No restrictions are imposed on the two nonsquare cells beyond distinctness.
