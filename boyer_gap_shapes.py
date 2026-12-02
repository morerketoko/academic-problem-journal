from math import gcd, isqrt
from sys import argv


def kernels(limit):
    result = list(range(limit+1))
    for factor in range(2,isqrt(limit)+1):
        square = factor*factor
        for value in range(square,limit+1,square):
            while result[value]%square==0:
                result[value] //= square
    return result


def match(delta, center, anchor):
    hyp, scale = center
    other, multiple = anchor
    cc = (hyp*multiple)**2
    pivot = (other*scale)**2
    step = delta*(scale*multiple)**2
    offset = abs(pivot-cc)
    if len({0,offset,step,offset+step,abs(offset-step)})!=5:
        return None
    if not any(val>=0 and isqrt(val)**2==val for val in (2*cc-pivot-step,2*cc-pivot,2*cc-pivot+step)):
        return None
    divisor = gcd(cc,gcd(offset,step))
    return cc//divisor,max(offset,step)//divisor,min(offset,step)//divisor


def scan(bound, matcher=match, ordered=True):
    cores = kernels(2*isqrt(bound))
    first, extra, hits = {}, {}, set()
    triangles = pairs = 0
    for outer in range(2,isqrt(bound)+1):
        for inner in range(1+outer%2,min(outer-1,isqrt(bound-outer**2))+1,2):
            if gcd(outer,inner)!=1:
                continue
            hyp = outer**2+inner**2
            delta = cores[outer]*cores[inner]*cores[outer-inner]*cores[outer+inner]
            difference = 4*outer*inner*(outer**2-inner**2)
            scale = isqrt(difference//delta)
            assert delta*scale**2==difference
            row = hyp,scale
            triangles += 1
            if delta not in first:
                first[delta] = row
                continue
            for prior in [first[delta],*extra.get(delta,())]:
                choices = ((prior,row),(row,prior)) if ordered else ((prior,row),)
                pairs += len(choices)
                for center,anchor in choices:
                    result = matcher(delta,center,anchor)
                    if result:
                        hits.add(result)
            extra.setdefault(delta,[]).append(row)
    return triangles,len(first),pairs,sorted(hits)


if __name__=='__main__':
    print(scan(int(argv[1]) if len(argv)>1 else 2000000))
