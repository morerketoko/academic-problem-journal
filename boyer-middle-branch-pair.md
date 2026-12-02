# The two middle branches are one rational-point problem

In the fixed (3,4,5) direction, let a denote z on the (s,e,h)=(0,1,15) branch. Its five required rational squares are

    P = [a, 5(a+11), 5(a+36), 15(a+6), 75(a+66)].

For b on (0,-1,10) the list is

    M = [b, 5(b-11), 5(36-b), 10(b-6), 50(66-b)].

There is a bijection of admissible positive rational parameters, without a height restriction:

    b = 36(a+11)/(a+36),     a = 36(b-11)/(36-b).

Indeed, indexing the lists from 1, substitution identically gives

    M = [36 P2/P3, 625 P1/P3, 150^2/P3, 100 P4/P3, 100 P5/P3].

In particular the implication that each entry is a rational square runs BOTH ways: first recover P3 from M3, then recover the four other entries. The interval a>0 maps bijectively onto 11<b<36; the minus branch cannot extend beyond the closed interval because M2 and M3 must be nonnegative. Neither endpoint is a solution: at b=11 the first entry is not a square, and at b=36 the second entry is 125. The plus endpoint a=0 likewise fails P2. The known degenerate parameters a=9 and b=16 correspond. This identifies parameter sets, not a new magic square or a proof of exhaustiveness. A classification of either middle branch immediately classifies the other.

Discovery: in the signed coordinate x=e*z the transformation is x -> -36(x+11)/(x+36). It fixes -6 and -66 individually; in t=(x+6)/(x+66) it is simply t -> -t. No extra elliptic quotient or rank assumption is needed.
