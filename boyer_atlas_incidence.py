from itertools import combinations
from math import gcd
from sys import argv

from boyer_rudin_five import scan


excluded = {(5,12,29), (7,19,26), (4,15,34), (4,19,34), (1,18,37),
            (17,21,38), (13,31,57), (18,23,28), (10,13,23), (8,23,38), (2,21,44)}


def excluded_mask(mask):
    for group in combinations(mask, 6):
        if len({left+right for left,right in zip(group,reversed(group))}) != 1:
            continue
        distances = [group[5-i]-group[i] for i in (2,1,0)]
        if tuple(d//gcd(*distances) for d in distances) in excluded:
            return True
    return False


if __name__ == '__main__':
    prior = scan(24, argv[1])
    pending = [(a,b,mask) for a,b,mask,_ in prior if not excluded_mask(mask)]
    ratios = sorted({(a,b) for a,b,_ in pending})
    assert len(prior)==46 and len(pending)==20 and len(ratios)==8
    print('remaining masks, ratios:',len(pending),ratios)
