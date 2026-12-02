# Two complete composite slots constrain their distinguishing prime

Suppose a primitive nonsquare center has two complete composite slots C±(A+B), C±(A−B). Suppose their Gaussian directions of norm C can be represented by gT and conjugate(g)T, up to units and conjugation. Write g=a+ib,T=u+iv. The signed offsets are the imaginary parts of the squared directions; changing either sign just swaps or negates the recovered basic offsets. Taking their half-sum and half-difference gives, up to signs and permutation,

    C=(a²+b²)(u²+v²), A=2(a²−b²)uv, B=2ab(u²−v²).

Both norms are odd. Since u²−v² is odd and 8 divides B by `boyer-mod24.md`, the even coordinate of g is divisible by four. Thus Norm(g) is 1 mod 8. This argument does not need a cutoff or a rank computation.

Also Norm(g) cannot be a quadratic nonresidue mod 7. Indeed u,v cannot both vanish there: otherwise all offsets and the center would be divisible by 7. For a nonsquare Norm(g) both pairs of coordinates may be normalized projectively mod 7, which scales all entries by a nonzero square. The nonsquare norm directions are exactly (a,b)=(t,1), t=2,3,4,5. For each one and each of the eight (u,v)=(s,1) or (1,0), at most two of C+A,C−A,C+B,C−B are square residues including zero. Three are necessary because the center is not square. This is only 32 cases; the exact enumeration is also contained in the local sieve of `boyer-paired-direction.gp` (its modulus 49 test descends to 7).

For C=pqr with three distinct odd split primes, two distinct complete pairs differ in exactly one prime choice up to simultaneous conjugation, as in `boyer-gaussian-elbow.md`. Here g has that prime norm. In a basic omission the distinguishing prime for the two complete composite slots must therefore be 1 mod 8 and a quadratic residue mod 7 (the prime 7 does not split).

**Infinite excluded family.** Take distinct primes q=29 mod 168 and r=73 mod 168. No primitive seven-square grid has center 5qr, with no upper bound on either q or r. At 5 the valuation is one, forcing a basic omission by `boyer-center-local.md`. Neither 5 nor q is 1 mod 8, and r=3 mod 7 is a nonresidue. Consequently none of the three can distinguish the complete composite slots. Both arithmetic progressions contain infinitely many primes by Dirichlet's theorem. The centers are 1 mod 24 and are square units mod 7; the obstruction is on a factor, not merely the center's residue. No claim is made about centers outside this family.

The accompanying GP script also tests arbitrary placements of the two known directions for g=2+i,3+2i,4+i by local tests and rank-zero quartics. Omitting T on the real axis does not lose distinct grids, since then the two starting offsets agree in absolute value. Only four of the 24 placements per g are certified; the others are not nonexistence results.
