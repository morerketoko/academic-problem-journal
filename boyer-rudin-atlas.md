# Transfer from Rudin square-progression tables

For reduced corner offsets a:b with 3≤a≤24 and 0<b<a, the combined tests exclude 162 of 178 ratios at every center. Of the 6408 seven-cell masks, only 46 remain across the other 16 ratios. This covers all eligible ratios with a≤16; the first survivor in lexicographic order is (17,12), offsets {-29,-17,-12,-5,5,12,29}. A surviving mask is not a point.

**External input, not independently regenerated.** González-Jiménez and Xarles, *On a conjecture of Rudin on squares in arithmetic progressions*, [authors' computation page](https://verso.mat.uam.es/~enrique.gonzalez.jimenez/research/tables/rudin/rudin.html), lists TB5, TB6, TB7 for primitive subsets of {0,...,51} not certified to have only trivial points. Use the TB lists, not just the shorter lists of unresolved curves: a fully computed curve can have nontrivial points. Their Rudin.sage encodes I by sum(2^i). For a subset of square offsets, translate its first index to zero and divide differences by their gcd. The entries remain terms of a nonconstant arithmetic progression: its new first term is the old first selected cell and its new difference is the common offset scale times that gcd. Thus they give a nontrivial rational square-progression point. If the span is ≤51 and **neither orientation** occurs in the appropriate TB list, exclude the mask. No conclusion is taken from presence in a table. The trivial constant progressions do not correspond to distinct magic-square entries.

**Independent local computation.** On masks still open use the earlier rational rank-zero quartets and symmetric sextets. Also use the second quotient of a symmetric sextet: if h is its pair sum and d1,d2,d3 the pair differences, then u=2z+h gives four forms u², u²-d1², u²-d2², u²-d3² that are individually squares. Apply the existing quartic certificate to offsets 0,-d1²,-d2²,-d3², take both rational square roots of each surviving u², and check the original seven entries. Without external tables this additional test changes 219 remaining masks to 218 but closes no further ratio. The TB lists alone leave 252 masks; intersecting the tests leaves 46. These exclusions are not transferable to untested ratios.

Reproduce from the repository with `python -B boyer_rudin_five.py 24 /path/to/gp`. The program reads table data as decimal integers, not executable Sage code. On the tested files, the entry counts and SHA256 digests were:

    TB5  85173  1aafbd56a17e0faef0ebacdd07979992e6d90af4319f1ca3a0157b2704b279ba
    TB6 295498  a8352fdefa0c95bc3b3541db007ab8dc7122cf5658b61ac334dc0ecede0121fe
    TB7 313372  bd9d23d65c13f568a1b3bf69239d5ef3965fd1eb45ab3d0c645f41ad532ea61a

The known nonconstant pattern {0,1,2,5,7} has code 167 and is retained (progression 1+24i); Bremner's seven-cell mask also passes the external test. Its ratio 825:247 is not in the small-ratio count.
