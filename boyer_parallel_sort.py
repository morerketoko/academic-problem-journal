from itertools import combinations
from math import isqrt
from sys import argv

import numpy as np

from boyer_gap_shapes import kernels
from boyer_parallel_rows import rows


def scan_sorted(bound):
    if not 5<=bound<=1000000000:raise ValueError(bound)
    top=isqrt(bound)
    core=np.array(kernels(2*top),dtype=np.int64)
    limit=bound//4+2*top+10
    keys=np.empty(limit,dtype=np.int64);directions=np.empty(limit,dtype=np.uint32)
    count=0
    for outer in range(2,top+1):
        inner=np.arange(1+outer%2,min(outer-1,isqrt(bound-outer*outer))+1,2,dtype=np.int64)
        inner=inner[np.gcd(outer,inner)==1];end=count+len(inner)
        keys[count:end]=core[outer]*core[inner]*core[outer-inner]*core[outer+inner]
        directions[count:end]=(outer<<16)+inner;count=end
    indices=np.argsort(keys[:count],kind='quicksort')
    repeats=0;pairs=0;hits=set()
    for start in range(1,count,250000):
        stop=min(start+250000,count)
        equal=np.flatnonzero(keys[indices[start:stop]]==keys[indices[start-1:stop-1]])
        for rel in equal:
            pos=start+int(rel);delta=int(keys[indices[pos]]);repeats+=1
            if pos+1<count and keys[indices[pos+1]]==delta:continue
            begin=pos-1
            while begin>0 and keys[indices[begin-1]]==delta:begin-=1
            shapes=[]
            for index in indices[begin:pos+1]:
                packed=int(directions[index]);outer,inner=divmod(packed,1<<16)
                gap=4*outer*inner*(outer*outer-inner*inner);scale=isqrt(gap//delta)
                assert delta*scale**2==gap
                shapes.append((outer*outer+inner*inner,scale))
            for first,second in combinations(shapes,2):
                pairs+=1;hit=rows(delta,first,second)
                if hit:hits.add(hit)
    return count,count-repeats,pairs,sorted(hits)


if __name__=='__main__':print(scan_sorted(int(argv[1])))
