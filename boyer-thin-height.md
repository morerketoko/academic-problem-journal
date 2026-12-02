# A height bound for all thin nonsquare centers

For distinct split odd primes p,q, a primitive seven-square solution with center C=q p^e must satisfy **p^e ≤ 96 q³**. In particular no such center exists for q≤1000, at any exponent. This does not assume positivity of the two nonsquare entries.

Write p=ππ̄ and q=ρρ̄ in the Gaussian integers. As in [the thin-center reduction](boyer-thin-centers.md), two complete opposite pairs have p-unit offsets; their signed offsets can be taken as minus the imaginary parts of π^(2e)ρ² and π^(2e)ρ̄². Indeed if z=(1+i)π^eρ then the signed offset is Re(z²)/2. Signs are harmless. A third complete pair has roots both divisible by p. Its Gaussian representation after removing their common p-part is (up to unit and conjugation) (1+i)π^(e−2k)σ, with σ either ρ or ρ̄, for some 1≤k≤e/2. This also covers e=2k. Its original offset is therefore, up to sign, the imaginary part of p^(2k)π^(2e−4k)σ².

Any three distinct offset slots among a,b,a+b,a−b obey an integer linear relation with nonzero signed coefficients m,n,l, each of absolute value ≤2. Absorb the offset signs into them. Put S=mρ²+nρ̄², H=π^(2k)S+lπ̄^(2k)σ². The relation says exactly that π^(2e−2k)H is real. H is a unit at π (meaning π does not divide H): only the first summand is divisible by π, since p≥5, q≠p. Thus H≠0. Conjugating the real integer gives π̄^(2e−2k) | H. In particular π̄^(2k) | H because e≥2k, so the definition of H gives π̄^(2k) | S. Here S≠0: writing ρ=u+iv, the real and imaginary parts of ρ² are both nonzero for a split odd prime, and cancellation would require both m+n=0 and m−n=0.

Taking complex absolute values now yields p^k ≤ |S| ≤ 4q and p^(e−k) ≤ |H| ≤ 6q p^k. Combining gives p^e ≤ 6q (4q)². These inequalities use |π|=√p, not p.

For q≤1000 the weakest bound is 5^e≤96·1000³<5^16, hence e≤15. Run `python -B boyer_thin_centers.py 1000`: the necessary congruences leave ten ordered pairs; its exact enumeration through e=1024 includes every exponent in this theorem. It finds no qualifying grid. The numerical conclusion is for this center shape only, not arbitrary nonsquare centers.
