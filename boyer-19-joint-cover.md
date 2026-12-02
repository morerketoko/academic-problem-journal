# A single simultaneous cover for the two 19:11 masks

The two outstanding masks for 19:11 are negatives of each other. Work with offsets `-30,-19,-11,0,8,11,30`; reflection replaces z=C/g by -z in the ratio tests. The following necessary conditions do not impose a height bound. They do not assert that the cover has no nondegenerate points.

Divide the selected linear forms by z-30. The exceptional z=30 cannot work since the cells at offsets -11 and 0 would have nonsquare ratio 19/30. With v=1/(z-30), choose square roots X²=1+19v and Y²=1+30v. Put λ=30/19, t=(Y-1)/(X-1). For v≠0, neither root has square 1, and v=4t(t-1)(λ-t)/(19(t²-λ)²). The four remaining square tests become rational quartics

    Fk=(t²-λ)²+4(k+30)t(t-1)(λ-t)/19,   k=-19,8,11,30.

For k=8,11,30 respectively write Fk=gk times its conjugate over K=Q(h), h²=2, choosing monic quadratics:

    g8  = t²-(4+2h)t+(90+60h)/19
    g11 = t²-(82+22h)t/19+30/19
    g30 = t²-(120+60h)t/19+(90+60h)/19.

**Result.** The signs of X,Y can always be chosen so that **all three gk are squares in K**. The fourth rational test F(-19) remains. Conversely a rational t passing these tests has all four rational quartic values square (the norm of a square is square); reconstruction still requires the finite nondegenerate chart and checking the original integer-grid conditions. The known degenerate choices t=0,1,λ,∞ represent v=0, not new grids.

**Global classes.** On the smooth quartic s²=Fk the divisor of gk has even orders: double zeros at the two ramification points and double poles at both infinities. Its monic leading coefficient gives evaluation class 1 at infinity. Evaluation modulo K-squares therefore factors through the rational elliptic group modulo doubling (the divisor/Weil-reciprocity pairing, normalized at a rational infinity). Neither infinity changes the resulting set. The script maps each quartic to the monic-quartic Jacobian and back, checks rank bounds agree (2,3,1), saturates the generators at 2, includes torsion, and verifies the representative against the actual number-field element. When Norm(g)=s², `2(Re(g)+s)g=(g+s)²`; if Re(g)+s=0 then g is rational. Rational representatives can drop a factor of 2 in K. This gives 8,16,4 possible classes, initially 512 triples.

**Joint sieve and normalization.** At split primes 7≤p≤151 other than 19, test the same projective t for all four rational quartics and the three twisted factors in one embedding. At infinity test leading coefficients, and retain the row at any prime dividing its representatives. The survivors are `(1,1,1)`, `(165,-165,-165)`, `(209,-209,-209)`, `(285,285,285)`. Independent sign changes on the conic act on t by `(t-λ)/(t-1)`, `λ(t-1)/(t-λ)`, `λ/t` and identity. Substitution and clearing the squared denominator changes each gk into a constant times itself or its conjugate. The two conjugates have the same square class whenever Fk is a nonzero square; the quadratics have no rational roots (each rational quartic is irreducible over Q). The three constant-class vectors plus identity are exactly the four sieve survivors. Each vector is self-inverse, so its sign change sends that class to the trivial triple without changing v. This last identification is an exact function-field identity, not extrapolation from finite-prime testing.

Run `gp -fq boyer_19_certificate.gp`. The count of unresolved layouts is unchanged; the reduction replaces a twist search by one explicit simultaneous system.
