# No axial or diagonal square-cell gap 24p for any prime p

In a nine-distinct integer grid with at least seven square cells, if a pair of square cells differs by 24 times a prime, its coordinate displacement must be a knight move (absolute components 1 and 2). This strengthens `boyer-gap-branches.md` from finiteness to exclusion, and covers diagonals as well. It does not prove existence of a knight-move example.

**Closing the five simultaneous Pell systems.** The 18 previously unresolved branches require u²=ap²+c and v²=bp²+d. The five distinct tuples (a,c,b,d) are exactly the input of `boyer-gap-thue.gp`, independently checked against the branch output by `boyer-gap-diagonal.py`. Eliminate constants to obtain a homogeneous ternary conic with diagonal coefficients (ad−bc,−d,c). Its rational point (1,√(a+c),√(b+d)) gives an integral matrix M parametrizing all projective points as `M*(m²,mn,n²)` with coprime integers m,n, infinity included. For prime p>31, (p,u,v) is primitive: a common divisor would be p and would force p² to divide both small nonzero constants c,d. Consequently the parametrized vector equals ±g(p,u,v), where g is its coordinate gcd. If H is the largest Smith invariant of M then H times the inverse matrix is integral, so g divides H by coprimality of m,n. This is a bound on a common divisor, not on p.

Writing the parametrizing forms P,U,V, let `F=(U²−aP²)/c=(V²−bP²)/d`. After clearing the common coefficient denominator e, solve the binary quartic Thue equations `eF(m,n)=e*g²` for **all** g dividing H. Each quartic is irreducible over Q. The PARI certificate uses `thueinit(...,1)` for unconditional initialization, filters primitive parameters, verifies the actual gcd and retests both original equations. Results (nonnegative primitive first coordinate, not necessarily prime):

| (a,c,b,d) | H | Thue right sides | first coordinates |
|---|---:|---:|---|
| (90,10,198,−2) |1080|32|1|
| (80,20,208,−12) |3840|36|1,19|
| (20,80,52,−48) |960|28|1|
| (2,−1,30,19) |2584|16|1|
| (10,90,22,−18) |120|16|1|

None supplies a prime above 31. The smaller prime 19 really passes the second pair of square tests, so the downstream seven-cell check matters. Direct `gapnorm(24*p)` for every prime up to 31 gives no grid. Together with the other 2662 branches already eliminated this excludes every case with a parallel witness.

**Other diagonal cases.** Among the 112 selections without a parallel witness, all 24 diagonal ones contain a third required square on the anchor line; the other 88 have knight displacement. For p>3 put the lower anchor at `(zp−h)²`, h|6, z=6/h. Equal spacing along the three collinear positions makes the third square `F=(zp−h)²+kp` for k=−24,12 or 48. With b=k−12, `(2z²p+b)²−(2z√F)²=b²−144` is a fixed nonzero integer. Exhausting its signed divisors yields only p=5 among primes greater than three; this was excluded by the full small-prime scan. The position census and divisor test are in `boyer-gap-diagonal.py`.

**All-layout consequence.** Every selection of seven slots contains a pair with displacement (1,0), one with (0,1), one with (1,1), and one with (1,−1); the respective minimum counts are 2,2,1,1. Thus in **every primitive solution** the four integers `|A|/24, |B|/24, |A+B|/24, |A−B|/24` are all composite. They are integers by the primitive mod-24 certificate, nonzero by distinctness, not prime by the preceding result, and not 1 by the additional direct `gapnorm(24)` test (two anchor pairs, 280 visits, zero hits). These are necessary conditions only; Bremner satisfies them. They impose no primality restriction on the corresponding knight combinations from this argument alone.
