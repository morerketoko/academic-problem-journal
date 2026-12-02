# Bremner's offset ratio cannot support eight squares

For positive g and offsets a=825g, b=247g, **seven is the exact maximum number of square cells**. Bremner's integer example attains seven. The upper bound covers every center and scale, not just the known center. It does not settle whether another seven-square example exists at this ratio or elsewhere.

Write the nine entries as C+gk, where k is one of 0, ±247, ±578, ±825, ±1072. At least seven squares imply C>0: for C<=0 at most five entries can be nonnegative. Set z=C/g. Any four square entries imply a rational point on `y²=prod(z+k)`, since the product of their roots can be divided by g². For k1 the first listed offset put u=1/(z+k1). The equation becomes `w²=prod(1+(kj-k1)u)` for j=2,3,4. If this cubic has coefficients l,b,c,1 in descending order, then (lu,lw) belongs to `Y²=X³+bX²+lcX+l²`. Include z=-k1 directly; X=0 cannot represent finite z on the other chart.

Exactly three of the 126 quartets gave certified rank zero. In each case the rational torsion has order eight; enumerating it gives the following full finite candidate lists, including the exceptional chart value:

| offsets | z candidates |
|---|---|
| -1072,-825,0,247 | -247,0,825/2,825,1072 |
| -825,-247,247,825 | -825,-247,0,247,825 |
| -247,0,825,1072 | -1072,-825,-825/2,0,247 |

None passes the four original tests: for positive z each z+k must be nonnegative and every pair product must be a rational square (g² times it is a square). This also checks possible zero cells rather than assuming them away. Among the 36 seven-cell masks, 24 contain at least one forbidden quartet. Every eight-cell mask does, as does the nine-cell mask. The remaining 12 seven-cell masks are not certified possible by this argument. Reproduce with `read("boyer_bremner_ratio.gp")` in PARI/GP; it computes ranks and torsion and counts masks directly.
