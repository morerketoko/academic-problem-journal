# Reflection pairs all six square-class branches

For the six necessary systems of `boyer-five-linear.md`, it suffices to classify **two unresolved positive-sign systems**, namely `(s,e,h)=(-1,1,35)` and `(0,1,15)`. This is a reduction of systems, not an exclusion of any additional rational parameter.

Write `a=z` on an e=+1 system, `b=z` on its partner with e=-1 and opposite s. In all three pairs the map and its inverse are

    b=36(a+11)/(a+36),    a=36(b-11)/(36-b).

Let P and M denote the five entries in the published square tests on the plus and minus side respectively, in the same order as in that file. For all three pairs the identities are

    M = [36 P2, 625 P1, 22500, d^2 P4, f^2 P5] / P3.

| plus s | minus s | d | f |
|---:|---:|---:|---:|
| -1 | 1 | 30 | 10 |
| 0 | 0 | 10 | 10 |
| 1 | -1 | 10 | 30 |

Since P3 and M3 are nonzero squares at admissible points, these identities transport each individual square condition in both directions. As in `boyer-middle-branch-pair.md`, b=11,36 fail the common tests, and the open intervals correspond bijectively. The upper row identifies the two previously separate unresolved outer branches. The lower row identifies the two already classified ones; it is not another exclusion.

The underlying curve coordinate also explains the reflection: put X=72+a+396/a and X'=72-b-396/b. Then X'=25X/(X-25), so V=1-50/X changes sign. The induced sign change of s keeps sV unchanged. Thus the pairing respects the seventh-slot expression and sends the known degenerate parameters 9 and 16 to one another. This does not assert sufficiency of the descent for constructing magic squares.

To check all fifteen square-test identities and the coordinate and inverse identities in exact rational functions, run `read("boyer_branch_reflection.gp")` from PARI/GP in this directory.
