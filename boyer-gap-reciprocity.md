# Quadratic reciprocity excludes ten more nonunit systems

Start with the 22 systems left after `boyer-gap-nonunit.md`. Their parameter is a prime `p>53`. Each listed quadratic `F(p)=a p²+b p+c` must be an integer square. The accompanying Python certificate prints each full system and its surviving necessary residue classes.

For `1≤h≤16`, `|k|≤52`, `gcd(h,k)=1`, `h+k` odd, the modulus `D=h p+k` is positive and odd. If `F(p)=u²`, then `(hu)² ≡ V (mod D)`, where `V=a k²−b h k+c h²`. Consequently the Jacobi symbol `(V/D)` cannot be −1, even when `D` is composite. Zero is retained. For nonzero `V` supported on 2, 3, 5, 7 up to sign, quadratic reciprocity and its supplements make this symbol periodic in the positive odd denominator modulo `840=8·3·5·7`, including nonunits. Thus one test per residue suffices, with no bound on the size of `p`.

First impose the four individual square conditions simultaneously modulo 256, 81, 125 and 49, projecting to 8, 3, 5 and 7 respectively. The projection can only enlarge the candidate set. Then intersect with the Jacobi conditions. Exactly 10 systems lose every residue, and 12 survive. Across those 12, only `p ≡ 1, 601, 839 (mod 840)` can occur. These are necessary conditions, not constructions. The all-unit case and the unrestricted magic-square question remain open in this investigation.

Reproduce from the repository root: `python -B boyer-gap-reciprocity.py`.
