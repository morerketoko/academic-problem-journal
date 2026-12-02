# Two complete Bremner center lines and an 85-digit index obstruction

**Whole centers.** For each `1<=k<=100000`, the primitive square centers `(17*5^k)^2` and `(25*17^k)^2` have no seven-square class except Bremner, at `c=425`. These are two lines of centers, not the entire rectangle in both prime exponents. A much stronger result below applies to one particular pair of hypotenuse valuations on the second line.

**Completeness of the band.** Write `c=N*p^k`, `N=q^e`. By Gaussian factorization two complete pairs have leg rotations `g_q^a*g_p^k` and `g_q^b*g_p^j` up to individually conjugating and multiplying by a unit, where `g_p=(u+i v)^2/p` and u is the first positive coordinate representing p. Enumerate `|a|,|b|<=e` with maximum e (lcm lemma); `0<=j<=k`. For equal indices only `a<b` is needed, since equal twists repeat an offset. For j=0 exclude b=0, which gives zero offset. For `d=k-j>0` and `N<=2^h`, `boyer-explicit-gap.md` gives the weaker integer band `d(d-192-64h)<=(32+128h)k` by `2096<2^12` and `p>4`. The implementation tests equal indices separately without this restriction. Each auxiliary modulus uses the two distinct list shifts when building its table; neither shift changes the period.

If there are three complete pairs the two-singleton mask need not apply. But `boyer-cofactor.md` implies `p^k<=6N³` in that case (apply its bound to the center, not its root). Thus it suffices to check all layouts directly through k=6 for `(N,p)=(17,5)` and k=4 for `(25,17)`. The exact support-box checks `python -B boyer_square_support.py 5:6 17:1` and `python -B boyer_square_support.py 5:2 17:4` returned respectively `(19,1,...)` and `(22,1,...)`, both with just `(180625,138600,41496)`. With exactly two complete pairs, each other pair must supply a square, so the 24-bit mask is necessary.

```powershell
Add-Type -Path ./BoyerPowerBand.cs -CompilerOptions /optimize
foreach($a in -1..1){foreach($b in -1..1){if($a -or $b){[BoyerPowerBand]::Scan(5,100000,1260,17,$a,$b)}}}
foreach($a in -2..2){foreach($b in -2..2){if([Math]::Max([Math]::Abs($a),[Math]::Abs($b)) -eq 2){[BoyerPowerBand]::Scan(17,100000,1260,5,$a,$b)}}}
```

The only surviving `(a,b;k,j;mask)` were `(0,-1;2,1;65536)` on the first line and `(-1,-2;1,0;2048),(-1,2;1,0;32768)` on the second. All are at the directly checked center 180625. Untwisted regression at `p=5,k<=5000` remained `1887691,8799,0` (band, table survivors, final survivors).

**Index locking on the second line.** Suppose two selected complete hypotenuses have 5 valuations **1 and 2**. Conjugations let us orient their rotations as `g_5*g_17^s, g_5²*g_17^t`, with arbitrary *signed* integers s,t, not ordered. In primitive normalization the center root is `25*17^max(|s|,|t|)`. Except for the already checked small three-pair centers, enumerate the 24-bit mask on the full residue square modulo 1260 (no band or index ordering here):

```powershell
[BoyerPowerBand]::Scan(17,1,1260,5,1,2,$true)
```

The 36 auxiliary primes in the base table leave **exactly one** of 1,587,600 classes: `(s,t)=(1259,0)` with mask `256`. The bit specifies simultaneous squares `1+U+V,1+2U+V`. The actual point `(-1,0)` has `U=-5544/7225,V=336/625`, giving `373²,23²` after multiplication by 180625.

For each prime r up to 199, lift that one class to `(s,t)=(-1+1260a,1260b)` modulo `1260r`. Use odd primes ell not dividing 85 for which `ell-chi_{-4}(ell)` divides `2520r`. The Gaussian norm-one group has order `ell-chi_{-4}(ell)`, so the squared generator has order dividing `1260r` even at split ell. The Python verifier also directly checks the required cycle closure. Enumerate all `r²` pairs and retain only simultaneous square residues for the same two cells, accepting zero as square. Each of the 46 prime lifts leaves only `(a,b)=(0,0)`; known point retention is asserted after each filtering stage. Therefore

`s=-1 mod M`, `t=0 mod M`, `M=1260*product(primes <=199)=9827901772521161557093990873975565484626875955278474190817220918334324535567523020600`.

This combines coprime moduli **on the quotient coordinates a,b**, so factors 2,3,5,7 are not lost even though they divide 1260. Reproduce with `python -B boyer_bremner_lifts.py 199`. Unless the signed indices are exactly `(-1,0)`, at least one has absolute value at least `M-1`. This does not impose the same bound on other 5-valuation pairs or prove uniqueness for unbounded indices.
