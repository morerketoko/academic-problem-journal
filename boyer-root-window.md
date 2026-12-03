# Three nearby roots: a global finite certificate

Write the distinct nonnegative square roots in increasing order. For **any** three of them `r,r+u,r+H` with `0<u<H`, in any seven-square grid, one has

`2r ≤ 96H²+16H+1`.

There is no prime-gap or square-center hypothesis. In fact, for each fixed window width there are only finitely many primitive grids with three roots in such a window, effectively enumerable without guessing a center bound.

**Collinear anchors.** Work in the parameter grid `{−1,0,1}²`, on which the values are affine. Collinear triples are equally spaced, so the middle value is the average of the endpoints. Hence `(4u−2H)r=H²−2u²`. The denominator cannot vanish for a solution; the numerator has absolute value at most `H²`. The gap of the first two squares is `u(2r+u)`. The existing `boyer-gap-norm.gp` exhausts grids at any such positive gap, including cases where the two nonsquares are negative. This proves finiteness also in the collinear case, where three anchors alone do not determine the grid.

**Noncollinear anchors.** Let `d` be the absolute determinant of the two difference vectors of the ordered anchor triangle. It is between 1 and 4: twice the area of a triangle in a side-two square is maximized at three corners. For each of the nine positions let `s,t` be the signed determinant numerators of its second and third barycentric coordinates, with positive denominator `d`. Both have absolute value at most 4. Define `L=su+tH`, `Q=su²+tH²`. The affinely interpolated value is `r²+(2rL+Q)/d`. If it is a square `y²`, then

`(dy−dr−L)(dy+dr+L)=E`, where `E=dQ−L²`.

At least three positions have nonzero defect `E`: the affine linear form `L` is nonconstant (its anchor values include zero and `dH`). On each of the three grid lines parallel to an axis along which `L` varies, `E` is a genuine quadratic and has at most two zeros. At most two of the three nonzero-defect positions chosen by the program can be nonsquares. At a remaining square, `|E|≤96H²` by the determinant bounds. If `dr+L>0`, integer squares unequal to `(dr+L)²` differ from it by at least `2(dr+L)−1`. If `dr+L≤0`, `dr≤|L|` directly. With `|L|≤8H` these give the stated bound.

**Exact enumeration.** For each of the three chosen defects try all signed divisors `k` of `E`. Necessarily `2dr=E/k−k−2L`. Reconstruct the entire affine grid from each positive integer candidate. Check integrality, primitivity, nine distinct values, and at least seven actual nonnegative squares. The script reduces ordered triangles by grid symmetries, not by permuting which value is assigned to which anchor. The primitive mod-24 condition permits considering only roots coprime to 6 and even differences. No bound is placed on the seven roots by the implementation except the stipulated width of the selected three.

`python -B boyer-root-window.py 64` returns no noncollinear hits and 26 possible collinear gaps. Piping the `64 gp` mode to PARI checks all 26 with no hit. The automatically loaded gap-41496 positive control recovers Bremner; that auxiliary control is not part of the width-64 search.

**Sharp first window.** At width 136 the noncollinear search returns exactly `(C,smaller offset,larger offset)=(180625,41496,138600)`. All 80 possible collinear gaps returned empty lists. Bremner's roots are `23,205,289,373,425,527,565`; the triple `289,373,425` has span 136, the smallest among its triples. Thus 136 is the attained global minimum span among triples of roots of primitive nine-distinct seven-square grids. Only Bremner attains it, up to grid symmetries. Every inequivalent primitive solution must have `r[i+2]−r[i]≥138` at every consecutive triple, since the roots are odd. This does not rule out such a solution with more widely spaced roots.
