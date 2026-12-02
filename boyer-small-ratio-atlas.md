# Unbounded center exclusions across small offset ratios

Normalize the two positive corner offsets to ga,gb with g>0, a>b>0 coprime. Of the 178 distinct-cell ratios with a≤24, **129 cannot give seven squares at any center or scale**. These include every such ratio with a≤10. Of 6408 seven-cell masks (36 per ratio), just 219 remain unresolved across the other 49 ratios. No seven-square point survived on any covered mask. The scan bounds the reduced offset ratio, not the entries, and says nothing about ratios beyond the range without a separate run.

For offsets k=ia+jb (i,j=0,±1) put z=C/g. A square cell makes z+k nonnegative, and the product of any even number of selected z+k must be a rational square. z>0 because at most five entries could be nonnegative otherwise. Test every quartet as in `boyer-bremner-ratio.md`: translate its offsets by minus the first offset and divide differences by their gcd d. In the normalized coordinate (z+k1)/d, the product of the four forms changes only by d^4. Cache the rank-zero torsion list in this coordinate; undo both operations before checking the actual seven entries. Include the exceptional chart value and zero cells.

Also test each six-element subset symmetric about sm/2 in the offset coordinate. The three positive pair differences are d*w1,d*w2,d*w3 with primitive w. Then X=((2z+sm)/d)^2 gives a point on `Y²=prod(X-wj²)`: each factor is 4(z+ki)(z+kj)/d² for the corresponding opposite pair. At certified rank zero enumerate all finite torsion points with square X and restore both possible signs of the square root. All finite candidates from either test must still pass nonnegativity and every pair-product square test on the seven required entries. These pair tests are necessary without assuming g itself square. A positive or undetermined rank upper bound is never used for exclusion.

Reproduce using PARI/GP:

    read("boyer_ratio_atlas.gp")
    total=0;closed=0;left=0;for(a=3,24,for(b=1,a-1,if(gcd(a,b)==1,my(r=ratioatlas(a,b));total++;closed+=!r[1];left+=r[1];if(#r[2],error("finite hit")))));print([total,closed,left])

Expected `[178,129,219]`. `ratioatlas(a,b)` returns `[uncovered masks, passing z on covered masks]`; the latter is not an enumeration on the former. Separately `ratioatlas(825,247)` returns `[9,[]]`, reproducing the previous Bremner-ratio result rather than incorrectly excluding its known point. Ratio 2:1 and equal offsets repeat entries and are not counted.
