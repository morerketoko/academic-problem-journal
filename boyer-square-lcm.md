# Square centers through 400,000,000,000,000

For an integer 3-by-3 magic square with seven or more square entries and a square center, the only primitive result through the stated center bound is the Bremner class. This is a finite computational exclusion, not a proof of uniqueness without a bound. Non-square centers are outside the search.

Write the four opposite pairs as center plus or minus each of A, B, A+B, A-B. At least two pairs are entirely square: six square entries outside the center cannot fit in four pairs with at most one complete pair. Write the center as c². If a complete pair has roots x,y then x²+y²=2c²; the legs (x+y)/2 and |x-y|/2 are integers forming a right triangle with hypotenuse c. Removing their common factor gives a primitive hypotenuse h, offset D=(c/h)²·4uv(u²-v²), and h=u²+v² for coprime opposite-parity u>v>0. Neither a zero leg nor a zero offset yields nine distinct cells. The primitive offset is coprime to h.

For *any* two complete pairs put L=lcm(h1,h2). Their offsets and center are multiples of (c/L)². At center L² the same two offsets divided by this square factor are multiples of four, so all six reconstructions of A,B (including half-sums) remain integral. Every square entry stays square after division. Thus a square-scale primitive grid has c=L. Conversely no common prime can divide L² and both scaled offsets at L: choose the hypotenuse carrying the full valuation of that prime. Every divisor of L is a product of primes 1 mod 4; each such divisor other than 1 occurs as a primitive hypotenuse (multiply one Gaussian prime above each rational prime to the required power, without its conjugate). This justifies the supported-multiplier sieve.

The layouts select either both A,B, both A+B,A-B, or one of each (two assignments and two relative signs). Only the four entries not already known square need testing. Signs and order of A,B do not affect the set of cells; distinctness fails exactly when the smaller absolute offset is zero or their ratio is 1 or 2. Modular square residues are only a rejection filter; survivors use integer-corrected roots.

PowerShell 7, from this directory:

```powershell
Add-Type -Path ./BoyerSquareLcm.cs -CompilerOptions /optimize
[BoyerSquareLcm]::Scan(1000)
[BoyerSquareLcm]::Scan(10000000)
[BoyerSquareLcm]::Scan(20000000)
```

| Maximum c | Unordered primitive pairs tested | Canonical hits (center,A,B) |
|---:|---:|---|
| 1,000 | 265 | (180625,138600,41496) |
| 10,000,000 | 17,667,313 | same |
| 20,000,000 | 38,747,751 | same |

Independent small check: for every c=1..1000 directly try every smaller root x=0..c-1, keep offsets c²-x² for which 2c²-x² is square, combine distinct offsets with gcd(c²,D1,D2)=1 and count all nine cells in each layout. This also gave 265 pairs and the same single hit.
