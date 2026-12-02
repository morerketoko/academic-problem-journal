# A million consecutive center exponents for every split prime below 100

There is no primitive seven-square grid with center `C=p^(2k)` for any split prime `p<100` and any `1<=k<=1000000`. This is an exclusion of whole centers, not a single layout, and has no upper bound on the other entries beyond the magic-square constraints. It is not a test of centers with two distinct prime factors.

**Finite band.** By `boyer-prime-power.md` any hit must have exactly two complete pairs with indices `k>j>=1`. There is one primitive full-valuation direction, so no equal-index exception. With `d=k-j`, `boyer-explicit-gap.md` implies `p^d <= (2096*4^(2m))^32` for `m=floor((k-1)/(2d))`. Since `p>=5>4`, `2096<2^12`, and `2m<=k/d`, this implies `d(d-192)<=32k`. The checker maintains the largest admissible integer d for this *weaker* bound; small k are intersected with `1<=j<k`. It never needs to construct the center or estimate a logarithm numerically.

**Modular certificate.** Choose `p=u²+v²`, let `g=(u+i v)^2/p`, and at each odd auxiliary prime ell other than p compute the cycle of `Im(g^(2k))` by multiplying Gaussian residue pairs until the full pair returns to `(1,0)`. The generator has norm one; its order divides `ell+1` at inert primes and `ell-1` at split primes. All cycles were checked to close. The normalized unknown cells are `1±W,1±Z`; the two offsets are either `(U+V,U-V)`, their halves, or `(u'±v',2u'±v')` with matched signs and `(u',v')` either ordering of the two complete offsets. Each of the two slots must contribute a square. Encode all `6*4=24` simultaneous layout/sign choices as bits, retaining zero as a square residue. A pair is rejected only if **no single bit survives every modulus**. The main table jointly precomputes all primes with cycle length dividing 1260 by `k,j mod 1260`; the rest are applied to surviving pairs on demand. The auxiliary list consists of all odd primes less than 1200 except p; split auxiliary primes are used only for residue tests, not as fields of Gaussian coefficients.

All eleven prime runs visited the same 3,868,327,694 band pairs each. Counts after the period-1260 table:

| p | table survivors | after remaining primes |
|---|---:|---:|
|5|24566036|0|
|13|25345784|0|
|17|24741135|0|
|29|26067581|0|
|37|24546371|0|
|41|34118347|0|
|53|25521433|0|
|61|24799724|0|
|73|24955851|0|
|89|28757211|0|
|97|28542913|0|

```powershell
Add-Type -Path ./BoyerPowerBand.cs -CompilerOptions /optimize
[BoyerPowerBand]::BremnerMask()
foreach ($p in 5,13,17,29,37,41,53,61,73,89,97) { [BoyerPowerBand]::Scan($p,1000000) }
```

**Controls.** The actual Bremner normalized offsets `138600/180625` and `97104/180625` leave precisely bit 32768 after all good moduli: both negative choices in the mixed difference layout. This is a control on the cell masks, not a claim about a pure prime-power center. At `p=5,k<=5000`, rerunning with period 1 (no first-stage table) checks all 1,887,691 pairs individually; it and the default table (8,799 survivors before the other moduli) both end with zero.

**Transfer without a prime-size cutoff.** Let M be the product of all odd primes below 1200 other than 5. For any Gaussian prime `pi` of split rational prime norm p with `pi ≡ 1+2i (mod M)` and `p>=5`, the same exclusion for `k<=1000000` follows from the p=5 run. Indeed `pi/conj(pi)` reduces at each auxiliary modulus to the exact generator used by that run (the conjugate is invertible because the norm 5 is coprime to M). The coarse band was uniform in p. No assertion that this is a necessary residue class is intended.
