# A forbidden sextet on the Bremner ratio

At a:b=825:247 the offsets ±247, ±578 and ±1072 (in units of g) cannot be six simultaneous squares. This is a restriction on the actual square cells, not merely the impossibility of an eighth square.

Put z=C/g with g>0. A square at each end of the d-pair makes z²-d² a rational square: its square root is the product of the two cell roots divided by g. For d=247,578,1072 this gives a point with X=z² on `Y²=(X-247²)(X-578²)(X-1072²)`. The rational group has rank zero and order four; its three finite points are exactly the distinct displayed roots with Y=0. Nonnegative cells force z≥1072, so only z=1072 could occur. At that point `1072²-578²=815100` is strictly between 902² and 903², contrary to the individual pair test. This includes the boundary case of a zero cell.

`read("boyer_bremner_six.gp")` in PARI/GP checks rank and torsion and recomputes the three earlier forbidden quartets. The minimal curve has coefficients `[0,0,0,-512822079,-3328702358850]`. Of the twelve seven-cell choices left by the quartet test, three contain the new forbidden sextet. Nine survive. Their omitted pairs (offset units) are:

    {247,825}, {-1072,825}, {247,1072}, {-247,247}, {-1072,-247},
    {-825,1072}, {-825,-247}, {0,247}, {-247,0}.

In particular if the center is not square, the other omitted cell must have offset +247 or -247. Then the three complete pairs must be ±578, ±825, ±1072. Bremner's actual example omits {247,1072}; the other survivors are not known examples. This is not uniqueness at this ratio, much less across all ratios.
