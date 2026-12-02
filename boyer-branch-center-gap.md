# From the group sieve to the integer center

For the (3,4,5) direction with both axis slots and the f+g slot complete, **any nondegenerate integral seven-square example has center C greater than `10^(86*10^33)`**. No restriction on other directions is claimed. This is an exclusion range, not a proof that the section has no points.

By the two exclusions, branch reflection and `boyer-branch-mw.md`, such a point produces a positive a=x(nG) on E with |n| >= 313986271960080719. Use base-two logarithms and h=log2(max(A,B)) for a reduced positive x=A/B. For duplication the homogeneous numerator and denominator are

    N=(A²-396B²)²,    D=4AB(A+11B)(A+36B).

Their gcd is at most R=4·396²·275²·900²: modulo A, A+11B, A+36B the unsquared numerator reduces respectively to -396B², -275B², 900B², and each modulus is coprime to B. The numerator is also coprime to B. Writing H=max(A,B), the unreduced maximum is at most 397²H⁴ and at least H⁴/10. For A<=B or A>=40B the numerator alone suffices; between them D>=4A³B. Therefore

    -59 < h(2P)-4h(P) < 18.

All doubles of a positive non-torsion point have positive x. Telescoping gives `h(P)-59/3 <= L(P) <= h(P)+6`, where L(P)=lim h(2^k P)/4^k is the x-coordinate normalization of the canonical height, so L(nG)=n²L(G). The exact reduced x-coordinate of 16G has floor(h)=397. Hence L(G)>=(397-59/3)/256>147/100. This argument uses no floating-point canonical height estimates.

The reflected plus coordinate gives |V|=(A²+22AB+396B²)/(A²+72AB+396B²); reflection only changes the sign of V. Cancellation divides 50·396, since the difference of denominator and numerator is 50AB, the denominator is coprime to B and its gcd with A divides 396. Its reduced denominator is consequently at least H²/19800. In the actual integer square, 8CV=-5(f-g), as follows from the direction formulas and is invariant under common scaling. Since f,g are integer offsets from C, the denominator of V divides 8C. Thus

    log2 C >= 2h(P)-log2(158400) > (294/100)n²-30.

Use log10(2)>3/10 and the coefficient bound above. The script `boyer_branch_center_gap.gp` checks the constants and rational-function identities exactly; the input group sieve and section hypotheses are as in the preceding notes.
