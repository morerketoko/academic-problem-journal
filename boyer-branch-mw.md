# A simultaneous Mordell–Weil gap for the two outstanding representatives

For either plus representative of `boyer-branch-reflection.md`, a solution yields a point on `E: y²=a(a+11)(a+36)`: divide the product of the first three square tests by 25. Write this point as `nG+D` with `G=(9,90)` and D rational torsion. Then

    D=O,    n ≡ 1 or -1 (mod 313986271960080720).

This concerns the group coefficient, not the numerator or denominator of a. In particular any parameter other than 9 must have |n| at least 313986271960080719. The congruence does not exclude still larger coefficients.

**Basis.** Cremona's ecdata, file `allgens/allgens.00000-09999` in `JohnCremona/ecdata`, row `2640 f 2`, records generator `(0,40)` on the minimal model `[0,-1,0,-340,1600]` and torsion `[2,2]`. Adding 16 to the original x-coordinate gives this model. On the original model `G+(-36,0)=(-16,-40)`, hence G itself is a free generator modulo torsion. Independently the script checks rank one, torsion order four and saturation at the primes needed for each finite quotient. Even without the global generator table the finite-quotient exclusions relative to G remain valid.

**Local test.** For a modulus m use every tested good prime p whose finite group exponent divides m (omitting coefficient primes). Reduction of nG+D then depends only on n modulo m and D. For a finite reduced point apply all five individual square tests modulo p, retaining zero residues. A point reducing to infinity has v_p(a)<0; as a itself is a square, dividing each linear form by a shows that its leading coefficient must be a square modulo p. This treats poles rather than dropping them. Keeping or discarding a residue is done separately for each representative and each torsion translate.

**Reproduce** in PARI/GP:

    allocatemem(240000000)
    read("boyer_branch_mw.gp")
    branchmw(5040,12000)
    forprime(q=11,43,branchmw(840*q,12000))

Every run returned counts `[2,0,0,0,2,0,0,0]`, with n=1,m-1 in both identity-torsion rows. The number of primes used for the eleven moduli in order was 88,59,63,62,60,58,56,55,56,59,62. All moduli share the factor 840, so the signs must agree; their least common multiple gives the displayed modulus. The signs ±1 both give a=9, the known repeated-cell parameter. This is not a uniqueness proof and only concerns the fixed direction and slot hypotheses.
