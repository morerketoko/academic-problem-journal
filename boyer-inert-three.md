# Primes 3 modulo 8 cannot divide a nonsquare entry

Let a primitive integer grid `C+iA+jB`, `i,j ∈ {−1,0,1}`, have at least seven integer square entries. The coordinates here are the parameter grid, not the displayed magic square. For every prime `q ≡ 3 (mod 8)`:

1. None of `C` or the four entries `C±A±B` is divisible by `q`.
2. If `q` divides any entry, that entry must itself be an integer square at an axial position `C±A` or `C±B`. There are exactly seven squares. The two nonsquares lie one in each of two explicitly determined pairs below. In particular **every nonsquare entry is free of prime factors 3 modulo 8**, without any assumption about gaps or the sign of the entry.

Proof. Both −1 and 2 are quadratic nonresidues modulo `q`. A pair of residues `(x,−x)` or `(x,2x)` with `x` nonzero therefore includes one nonsquare residue. If an entry vanishes, primitivity prevents both offsets vanishing. Reflect and permute the parameter axes as needed.

At a zero center the other eight positions form four opposite pairs, in directions `A,B,A+B,A−B`. At most one direction vanishes because every two corresponding coefficient vectors have determinant ±1 or ±2. Hence at least three positions fail.

At a zero parameter corner the entries are `iu+jv`, `0≤i,j≤2`. The disjoint pairs `(u,2u)`, `(v,2v)`, `(u+v,2u+2v)` already give three failures unless a direction vanishes. If `u` or `v` vanishes, one nonsquare residue repeats three times. If `u+v=0`, the residues are 0 three times, each of `±u` twice and each of `±2u` once: exactly three failures.

At a zero axial position the entries are `iu+jv`, `0≤i≤2`, `−1≤j≤1`. Neither `u` nor `v` can vanish, since in either case a nonsquare residue repeats three times. The disjoint position pairs `(v,−v)` and `(u,2u)` each contain one nonsquare residue. With at least seven actual squares these two failures exhaust all omissions, proving the claim, including the square status of the zero position itself.

Independent finite check: for each prime `q≡3 mod 8` below 400, place a zero in each position type, enumerate the projective offset directions `(1,t)` and `(0,1)` and both squareclasses of their scalar. Count quadratic residues including zero, verifying the bounds 6,6,7 for the center, parameter corner and axial positions, respectively. Run `python -B boyer-inert-three.py`. The proof does not rely on the cutoff.
