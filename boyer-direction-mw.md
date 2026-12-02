# Sieve from the square slots, across six more directions

For the complete slots C±f, C±g, C±(f+g), try each seventh slot C+s(f-g), s=-1,0,1. This sieve does not require the special square-class descent for (3,4,5). With U,V as in `boyer-three-pair-rank.md`, write W²=q²-4m²+4m²V²; this is a square because (C+f+g)(C-f-g)/C²=(W/q)². Put X=2q²/(1-V). Then X-q²=(XU/(2q))² and X²-16m²X+16m²q²=(XW/q)². Therefore the parameter maps to the elliptic curve given by the product of these two factors. V=1 is a repeated-cell case.

For each direction below, PARI certifies rank one and torsion order two. Take the base G returned by the script (its X-coordinate equals 2q³/(q-m) in all six runs). In the quotient by 2520E(Q) write P=iG+D, with D either O or the order-two point. Saturation for primes dividing 2520 is sufficient for this representation; a global generator is not required. For each good prime used, the finite group exponent divides 2520. Enumerate the FULL projective t-line over its residue field; retain X only when all three required homogeneous quadratics C+f+g, C-f-g, C+s(f-g) are squares, allowing zero. The other four slots are already squares by construction. The homogeneous pair defining X has no simultaneous zero at the tested primes (checked even for the retained input parameters); poles map to infinity. Thus every rational candidate's reduction passes. Iterate iG+D and intersect the allowed classes. This sieves coefficient classes, not just bounded integers or small centers.

| (m,n,q) | primes used ≤10000 | survivor counts for s=-1,0,+1 at D=O | at D nonzero |
|---|---:|---|---|
|4,3,5|31|4,4,4|4,4,4|
|5,12,13|37|8,4,4|4,4,8|
|12,5,13|32|2,4,2|2,4,2|
|8,15,17|40|4,4,4|4,4,4|
|15,8,17|47|2,4,2|2,4,2|
|7,24,25|38|12,10,8|8,10,12|

Each entry counts survivors out of 2520. For (12,5,13) and (15,8,17), when the seventh slot is either noncentral choice the two residues are exactly ±1 for BOTH torsion choices. These are classes containing known degenerate points, not proof that all rational lifts are degenerate. The (3,4,5) center bound must not be transferred to these directions.

Reproduce with `read("boyer_direction_mw.gp")` and `foreach([[4,3,5],[5,12,13],[12,5,13],[8,15,17],[15,8,17],[7,24,25]],v,directionmw(v[1],v[2],v[3],2520,10000))`. The function returns the actual six lists, not only their sizes.
