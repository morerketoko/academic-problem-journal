from math import gcd, isqrt
from sys import argv

from boyer_corner_local import obstruction


def batch(bound):
    known, candidates = [], []
    for num in range(2, bound + 1):
        for den in range(1, num):
            if gcd(num, den) != 1 or obstruction(num, den):
                continue
            witnesses = (num**2+den**2, 2*num**2-den**2, 2*den**2-num**2)
            target = known if any(val >= 0 and isqrt(val)**2 == val for val in witnesses) else candidates
            target.append(f'{num}/{den}')
    print('batch=[' + ','.join(candidates) + '];')
    print('print("degenerate-point ratios: ",[' + ','.join(known) + ']);')
    print('read("boyer_corner_global.gp");')
    print('old=0;prior=0;fresh=List();keep=List();for(idx=1,#batch,my(w=batch[idx]);'
          'if(globalcorner(w)[1],old++;next);if(selmercorner(w)[1]==0,prior++;next);'
          'if(threecorner(w,193)[1]==0,listput(fresh,w),listput(keep,w)));'
          'print([#batch,old,prior,Vec(fresh),Vec(keep)])')


if __name__ == '__main__':
    batch(int(argv[1]) if len(argv) > 1 else 150)
