# Fixed exponent: only finitely many primes can work

**Theorem.** Fix any integer `H>=1`. Across *all* split primes `p!=5`, only finitely many primitive seven-square grids can have center `(25*p^H)^2`. No enumeration of these exceptions is implied. The equal-valuation subfamily is finite even with H free; the unequal, positive valuation subfamily is finite for each fixed reduced ratio, even with its common multiplier free. The union over all ratios is not proved finite.

Take two complete pairs and let their primitive hypotenuses have p valuations `H,J` in descending order (the larger is H by the lcm lemma). When `J=0`, `boyer-twisted-ray.md` already gives just Bremner. When `J=H`, both leg vectors normalized by c are rotations `s^a z,s^b z` with `s=(2+i)/(2-i)`, `a,b` between -2 and 2. The actual complex numbers whose coordinates are the two opposite square roots may be written as `(1+i)c` times those rotations: the real and imaginary parts are the sum and difference of the legs, up to signs. Their quotient is `s^(b-a)` after the permitted choices of conjugations and signs. These are finitely many relative phases **independent of H and p**; equal offsets are forbidden. The genus-two fixed-relative-phase theorem in `boyer-relative-phase.md` applies.

For `0<J<H`, put `g=gcd(H,J), m=H/g,n=J/g`, and `x=z²`, `z=(pi_p/conj(pi_p))^g`. Write `S(t)=(t-1/t)/(2i)`, `K(t)=(t+1/t)/2`. The offsets divided by the center are `U=S(alpha*x^m), V=S(beta*x^n)`, where `alpha=s^(2a), beta=s^(2b)` and `max(|a|,|b|)=2`. Every additional cell has normalized value `f=1+A U+B V` for some nonzero rational A,B. At least one such cell must be square, and a rational square root is also a `Q(i)`-point of its double cover.

**Uniform branch bound for m>=10.** The numerator `x^m f` has degree `2m` and nonzero endpoints. At any multiple root, put `u=U,v=V,k=K(alpha*x^m),l=K(beta*x^n)`. The value and logarithmic derivative give `1+A u+B v=0` and `A m k+B n l=0`. Since `k²=1-u²,l²=1-v²`, elimination gives

`A² m²(1-u²) + n²(1+A u)² - B² n² = 0`.

The quadratic coefficient is nonzero. Each of at most two u values fixes v, allows at most two k values, and then fixes l. These data determine `alpha*x^m=k+i u` and `beta*x^n=l+i v`; coprimality of m,n makes the pair of powers injective on nonzero x. Thus at most four distinct multiple roots are possible. Each has multiplicity at most four: the five monomials with distinct exponents `0,±m,±n` give an invertible Vandermonde matrix for logarithmic derivatives of orders zero through four at a nonzero point. There are consequently at least `2m-16` simple nonzero roots. For `m>=10` there are at least four; each lifts to two simple branch points under `x=z²`. The double cover has genus at least three by Riemann-Hurwitz. This argument does not require a generic choice of twist.

**Small m.** For `2<=m<=9` use the necessary single or product templates in `boyer-twisted-ray.md`, which also handle a third complete pair. The verifier reduces at a Gaussian prime over 1009, clears `x^m` (or `x^(2m)` for products) and counts polynomial roots of multiplicity exactly one over the algebraic closure. For `P` of degree less than 1009, with `G=gcd(P,P')`, the count is `deg((P/G)/gcd(P/G,G))`. Nonzero simple roots lift in characteristic zero by Hensel's lemma. Clearing the power of x introduces no zeros at those roots and gives a square multiplier after `x=z²`. In PARI/GP:

```gp
\r boyer_twist_branch.gp
smalltwists(5,2,9)
```

Output `[432,4,[2,1,-2,-2]]`: 432 ratio/twist combinations, each tested on 14 templates, with a minimum of four simple roots per template. Thus the same genus bound suffices. By Faltings (Invent. Math. 73, 1983, DOI 10.1007/BF01388432), each smooth projective model has finitely many `Q(i)`-points; singular or omitted affine points add at most finitely many. A given z fixes p and g by its Gaussian prime valuations, and each layout fixes the grid. For fixed H there are only H+1 choices of J, proving the theorem.

**Effective result at H=2.** `J=1` is completely excluded, not just finite. Run `for(a=-2,2,for(b=-2,2,if(max(abs(a),abs(b))==2,twistedray(5,2,1,a,b))))` after loading `boyer_twisted_ray.gp`. All 16 reports had empty hits and peak at most six, for every p and every common multiplier of the 2:1 ratio. `J=0` gives no grid at H=2 since Bremner has H=1 for cofactor 25. Hence only the equal-valuation family remains at H=2, and `boyer-equal-valuation.md` explicitly rules out the same relative-density 7/2048 prime subset for these entire centers as for H=1. Finiteness of the other exceptions is not an explicit list or a uniqueness proof.
