# An unbounded two-prime family containing Bremner

Fix the root of a primitive square center to be `c=17*p^(2h)` for any split prime `p != 17` and any `h>=1`. Suppose two complete opposite pairs have primitive Pythagorean hypotenuses of p-adic valuations `2h,h`, respectively. **Bremner is the only equivalence class.** There is no cutoff in either p or h. This does not cover equal valuations, zero smaller valuation, or arbitrary valuation ratios. The hypotenuse language and primitive scaling are as in `boyer-square-lcm.md`.

For a split cofactor prime q let `s=pi_q/conj(pi_q)` and `z=(pi_p/conj(pi_p))^h`. With valuations `mh,nh`, `m>n>0`, the signed normalized offsets are `U=Im((s^a z^m)^2)` and `V=Im((s^b z^n)^2)`. Indeed, factor each primitive right triangle's Gaussian leg vector of norm hypotenuse squared, and divide by its hypotenuse. Conjugating the whole leg vector reverses its p orientation without changing the absolute offset; units only change the sign or leave it fixed. Hence all relative q orientations are covered by `a,b in {-1,0,1}`, where zero means the cofactor is absent. At least one is nonzero by the lcm property. No assumption that there are exactly two complete pairs is needed.

**Necessary square templates.** For the layout with U,V basic, any additional square gives `1±U±V`. When both are diagonal combinations, the two other offsets are `(U±V)/2`; take one square from each and multiply, or take both from one offset W and use `1-W²`. In a mixed layout the remaining offsets are a signed sum and either `2U±V` or `U±2V` up to sign. If the signed sum contributes no square the other offset W must contribute both, again giving `1-W²`. Thus these templates also cover three complete pairs and eight or more squares. Actual hits are verified by counting all nine distinct integer cells.

**Why the search terminates.** At the prime above p where z has a pole, expand the square root of the template at infinity as in `boyer-effective-rays.md`. The leading square root for the basic and cross-product cases gains a factor `s^a` and `s^(2a)`, respectively. For `1-W²` take `i` times the leading coefficient of W. The series coefficients are integral away from 2 and q. The actual rational root T has denominator dividing c for a single entry, or c² for a product (including the two opposite cells). Let D clear the coordinates of the positive-power coefficients and also contain q, or q² for a product. The rational number `D(T-B(z))` is integral: the truncated branch after choosing the sign gives integrality above p; conjugation gives it at the other prime above p; D clears the q denominator since z is a q-unit. At 2 the rational T has odd denominator. The archimedean bound, polynomial endpoint divisibility, and inert sieves now apply as before. In the dyadic mask use `min(2^(1+v2(D)),256)`, not `min(2D,256)`. The p mod 8 shortcut is disabled. Every scanned polynomial is checked nonzero; a zero identity would abort rather than silently yield a certificate.

Reproduce in PARI/GP from this directory:

```gp
\r boyer_twisted_ray.gp
for(a=-1,1,for(b=-1,1,if(a||b,twistedray(17,2,1,a,b))))
```

| a,b | surviving shifts | candidate (p,h) before discarding p=q | peak |
|---|---:|---:|---:|
| -1,-1 | 290 | 85 | 5 |
| -1,0 | 258 | 81 | 6 |
| -1,1 | 226 | 73 | 5 |
| 0,-1 | 180 | 74 | 7 |
| 0,1 | 180 | 74 | 6 |
| 1,-1 | 226 | 73 | 6 |
| 1,0 | 258 | 81 | 6 |
| 1,1 | 290 | 85 | 5 |

Only `(p,h)=(5,1)` produces a hit: center 180625 and basic offsets 41496,138600. Independent integer-root check: the pairs of roots `(289,527)` and `(205,565)` give offsets 97104 and 138600 and primitive hypotenuses 25 and 85. In particular the certificate recovers the known solution in the search itself rather than merely calling a separate positive-control grid counter.

With the six additional inert-prime filters disabled, `twistedray(17,2,1,0,-1,1)` tests 13073 shifts, produces 2216 candidates, and again yields only that grid. The ordinary one-prime regression `ray(12,11,2)` remains `[12,11,44,36,5]`.
