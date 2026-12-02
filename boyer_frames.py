from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm


def cross(first, second):
    return tuple(first[(slot+1)%3]*second[(slot+2)%3]-first[(slot+2)%3]*second[(slot+1)%3] for slot in range(3))


def dot(first, second):
    return sum(left*right for left,right in zip(first,second))


def frame(points):
    first,second,third,last = points
    dual = (cross(second,third),cross(third,first),cross(first,second))
    weights = tuple(dot(last,col) for col in dual)
    return (dual,weights) if dot(first,dual[0]) and all(weights) else None


def run(seed, verbose=False):
    grid = [(1,hor,ver) for hor,ver in product((-1,0,1),repeat=2)]
    outputs = set()
    frames = [points for points in combinations(grid,4) if frame(points)]
    source_coords = set()
    for points in frames:
        for ordered in permutations(points):
            _,weights = frame(ordered)
            weighted = tuple(weight*dot(point,seed) for point,weight in zip(ordered,weights))
            source_coords.add(weighted)
    for target in frames:
        dual,weights = frame(target)
        multiple = lcm(*weights)
        rows = [tuple(value*(multiple//weight) for value in col) for col,weight in zip(dual,weights)]
        for coords in source_coords:
            center,first,second = (dot(row,coords) for row in zip(*rows))
            common = gcd(center,first,second)
            large,small = sorted((abs(first)//common,abs(second)//common),reverse=True)
            if center and small and large not in (small,2*small):
                outputs.add((abs(center)//common,large,small))
    histogram = Counter()
    hits = []
    near = set()
    for center,large,small in outputs:
        cells = [center+hor*large+ver*small for _,hor,ver in grid]
        count = sum(value >= 0 and isqrt(value)**2 == value for value in cells)
        histogram[count] += 1
        if count >= 6:
            near.add((center,large,small))
        if count >= 7:
            hits.append((center,large,small))
    assert seed in outputs
    if verbose:
        print('frames:',len(frames),'correspondences:',24*len(frames)**2,'outputs:',len(outputs),'histogram:',sorted(histogram.items()),'hits:',sorted(hits))
    return near,set(hits)


if __name__ == '__main__':
    known = (180625,138600,41496)
    near, hits = run(known,True)
    assert hits == {known}
    visited = {known}
    for depth in range(2,5):
        frontier = near - visited
        if not frontier:
            break
        for seed in sorted(frontier):
            successors,winners = run(seed)
            near.update(successors)
            hits.update(winners)
        visited.update(frontier)
        print('depth:',depth,'expanded:',len(frontier),'unexpanded:',len(near-visited),'winners:',sorted(hits),flush=True)
