# Excluding a whole fixed-gap prime-power branch via an integer product

For a pure square center `p^(2k)` write the two complete indices `k>j>=1` and `d=k-j`. The certificate below excludes gap one **for every split prime p below 100 and all k**, not just to a search height. It also excludes gaps two and three for p=5. It is designed to handle several locally unavoidable degenerate index classes at once. It does not infer a uniform result when p or d varies without bound.

**Upper bound.** As in `boyer-fixed-gap.md`, one singleton gives `T²=1+q z`, `z²+w²=1`, with `q` one of `±2 Re(g^d)/b, ±2 Im(g^d)/b`, `b=1,2`, `g=pi/conj(pi)`. The complete-pair hypotheses force one square from each other pair, so in the mixed layout the remaining simple sum/difference slot suffices. The denominator of q is `p^d`, so `K=q²` differs from 0 and 1, and `K<=4`. `X=-T²,Y=T q w` satisfy `Y²=X³+2X²+(1-K)X`. Let `m=3p^d`. The ordinary short-Weierstrass coordinates `x=m²(X+2/3), y=m³Y` are rational p-integers and its integral coefficients are `a=-m⁴(1/3+K), b'=m⁶(-2/27+2K/3)`. Thus `|a|<=5m⁴`, `0<Delta=4m^12 K(1-K)^2<=144m^12`. The first normalized offset has p valuation `-2k` and the second `-2j`, so the singleton T² has valuation `-2k`. Hence `v_p(x)=2d-2k`.

Apply Hajdu and Herendi, *Explicit bounds for the solutions of elliptic equations with rational coefficients*, Theorem 2 (one finite denominator prime, largest prime p), to this integral cubic. For a completely integer upward rounding let `D=144m^12`, `L(u)=bit_length(u)`, `c1=11(1+isqrt(D))(8+L(D))^4`, `c2=10000 max(400m^8,256D)`. Then the natural logarithm of the rational height of x is bounded above by

`B=7*10^124*2^55*p^24*L(p)^6*c1*L(c1)^2*(21c1+2+L(c2))`.

These dominate the constants and logarithms of their Theorems 1 and 2, including `log*(p)` and `log(e c2)`. The denominator of x gives `(2k-2d) log p <= B`, so `k<=d+B=:H`. No solubility, rank or generator calculation on the elliptic curves is assumed.

**Lower bound through a product, not one residue.** Use the 24 simultaneous layout/sign bits of `boyer-million-power-band.md`. At period 1260 enumerate every high-index residue k with low index `k-d`, retaining its surviving bits at auxiliary moduli whose actual rotation period divides 1260. Fix each surviving base residue c separately. For distinct primes r>=11 test its r lifts `k=c+1260i mod 1260r` **for which `r` does not divide `F(k)=k(k-d)(2k-d)`**. Use odd auxiliary primes ell distinct from p with `ell-chi_{-4}(ell)` dividing `2520r`. The squared rotation then has order dividing `1260r`, checked by modular powering. At every modulus retain the same layout and signs. If all these lifts fail, `r|F(k)` for every actual solution in that base class. It is *not* necessary that all possible lifts select the same factor of F(k). Omitting moduli with trivial step or failing to certify a particular r cannot cause a false exclusion.

Multiply the distinct successful r's until the product exceeds `2H³`. For a solution `k>d`, `0<F(k)<2k³<=2H³`; divisibility by the product is then impossible. A separate full product is required for every surviving base class. All comparisons in `boyer_gap_product.py` use integers, not rounded logarithms.

| p | d | number of base classes | threshold bits | lowest terminal product bit length |
|---:|---:|---:|---:|---:|
| 5 | 1 | 4 | 1981 | 1990 |
| 5 | 2 | 8 | 2079 | 2083 |
| 5 | 3 | 4 | 2173 | 2180 |
| 17 | 1 | 4 | 2196 | 2196 |
| 13 | 1 | 4 | 2146 | 2147 |
| 29 | 1 | 4 | 2284 | 2287 |
| 37 | 1 | 4 | 2328 | 2330 |
| 41 | 1 | 4 | 2345 | 2350 |
| 53 | 1 | 4 | 2387 | 2395 |
| 61 | 1 | 4 | 2410 | 2416 |
| 73 | 1 | 4 | 2443 | 2444 |
| 89 | 1 | 4 | 2475 | 2481 |
| 97 | 1 | 4 | 2489 | 2491 |

Run `python -B boyer_gap_product.py p d 3000` from the repository. All listed cases returned true; equal bit lengths are not used to infer a strict inequality. `python -B boyer_gap_product.py --self-test` uses direct Gaussian-integer powers and nine-grid offset formulas to independently reproduce all 450 tested 24-bit masks for p=5,17, gaps 1 through 3 and moduli 11,19,43, at 25 indices per case. Earlier finite searches are not needed to close a small-height interval.
