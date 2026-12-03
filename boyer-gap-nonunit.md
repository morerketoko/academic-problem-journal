# Six exclusions among the 28 nonunit branches

Scope: use the 28 necessary systems returned by `exact()` in `boyer-gap-lift.py`, with prime `p > 53`. No statement here covers the all-unit case or proves uniqueness of Bremner's square.

* Four systems with `w=5` require both `u²=3p²−2` and `v²=47p²+2`. The triple `(p,u,v)` is primitive since `p` is an odd prime and cannot divide `u`. Applying the conic-parametrization and certified quartic Thue reduction in `boyer-gap-thue.gp` yields Smith bound 100, nine divisor cases, and only `|p|=1` after filtering. The conic base point is `(1,1,7)`.
* Two systems with `w=1` require `u²=10p²−24sp+18`, `v²=40p²+48sp+108` for `s=±1`. Take nonnegative roots. Since `u>3p` for `p>53`, the integer `d=v−2u` has absolute value at most `(144p+36)/(v+2u)<26`. For each integer from −26 to 26, solve `(v²−4u²−d²)²−16d²u²=0` after replacing the squares by their quadratics. Exhausting the rational roots and testing both squares leaves no integer `p>53` for either sign.

Run `gp -fq boyer-gap-nonunit.gp` from the repository root. The remaining 22 systems are unresolved by these tests.
