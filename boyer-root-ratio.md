# Finiteness for every prescribed ratio of three root gaps

Fix **any** rational `0<t<1`. Up to symmetry there are only finitely many primitive nine-distinct integer seven-square grids containing three positive roots `r,r+tH,r+H` with `H>0`. Neither `r` nor `H` is bounded in advance. In particular there are only finitely many primitive examples containing a three-term arithmetic progression of roots (`t=1/2`). Bremner is one of them: `205,289,373`. Finiteness does not establish that it is the only one or give a height at which to stop searching.

**Noncollinear case.** Use the signed barycentric determinants `(s,v)` with positive denominator `d` from `boyer-root-window.md`. Put `X=dr/H`. At every extra square the monic quadratic

`P(X)=X²+2(st+v)X+d(st²+v)`

is a rational square, namely `(dy/H)²`. Among the other six cells choose the four required to be squares. For every such layout and every rational `t` strictly between zero and one, **three of the four quadratics have six distinct roots altogether over the algebraic closure**. This last assertion is finite symbolic algebra, not a sampled-ratio test:

* For `P=X²+2aX+b`, test its discriminant via `a²−b`. For `Q=X²+2cX+e` test common roots via `(b−e)²−4a(a−c)(b−e)+4b(a−c)²`, their resultant.
* Each expression is an integer polynomial in `t`. For each candidate triple take the union of the rational roots in `(0,1)` of its three discriminant tests and three resultant tests. If one test vanishes identically, discard that triple. Intersect the exceptional sets across the remaining triples.
* Exact polynomial factorization over the rationals gives an empty intersection in **all 855 cases** (57 ordered triangle orbits, 15 choices of four extra cells); each case has at least one triple not discarded identically. This allows the successful triple to depend on `t`.

Fixing `t` now gives a squarefree sextic `P₁P₂P₃`. Its smooth projective double cover `Y²=P₁P₂P₃` has genus two. By Faltings' theorem its rational points, hence the possibilities for `X`, are finite. Each `X` and ordered layout fixes every grid entry divided by `H²`. A positive rational scaling class contains at most one integer vector of gcd one.

**Collinear case.** The middle of the line is the middle square, so `x=r/H=(1−2t²)/(4t−2)`; at `t=1/2` there is no solution. Require `x>0`. After division by `H²` the anchor line starts at `A=x²` and has step `B=x+1/2`. Every other cell is `A+kB+vT` for a rational transverse variable `T`. Writing the displacement from the first anchor as `(i,j)` and the unit anchor step as `(dx,dy)`, take `k=i·dx` if `dx≠0`, else `k=j·dy`, and `v=dx·j−dy·i`. Off the anchor line `v≠0`.

The four required linear polynomials have distinct zeros. Indeed for two slope pairs `(k,v),(l,w)` with `v=w` the intercepts differ. Otherwise a shared zero forces `A/B=c=(lv−kw)/(w−v)`, hence `2x²−2cx−c=0`. For every positive rational root of this quadratic the certificate tests whether `A+B` is a rational square, as the middle anchor requires. None passes, across 16 oriented lines and their 15 choices each. This checks all ratios at once.

The curve obtained by adjoining the four square roots to `Q(T)` is geometrically connected of degree 16: each radicand has a distinct simple zero, so no nonempty product is a square even over the algebraic closure. The smooth compactification branches over four finite points and infinity, all with ramification index two (at infinity all four radicands have odd valuation, with a common ramified square root of a uniformizer over the algebraic closure). Riemann–Hurwitz gives `2g−2=−32+5·8=8`, so `g=5`. Faltings again gives only finitely many rational values of `T`; primitive normalization removes scaling as before.

**Consequence.** Any infinite family of inequivalent primitive solutions must eventually avoid every finite set of reduced root-gap ratios, even if any one of its triples may be selected. Equivalently the minimum, over all triples in a grid, of `H/gcd(H,u)` must tend to infinity along any sequence of distinct solutions. This is a qualitative restriction and does not settle the unrestricted question.

Reproduce with `python -B boyer-root-ratio.py` (SymPy). The arithmetic check prints `855 [] []` and `collinear 240 []`. The finiteness theorem used here is G. Faltings, *Endlichkeitssätze für abelsche Varietäten über Zahlkörpern*, Invent. Math. 73 (1983), 349–366, DOI `10.1007/BF01388432`.
