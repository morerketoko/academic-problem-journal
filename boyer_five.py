from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm
from sys import argv

from boyer_frames import frame, run


def matrices():
    grid = [(1,horizontal,vertical) for horizontal,vertical in product((-1,0,1), repeat=2)]
    bases = [group for group in combinations(grid,4) if frame(group)]
    sources = set()
    for group in bases:
        for points in permutations(group):
            _, weights = frame(points)
            sources.add(tuple(tuple(weight*value for value in point) for point,weight in zip(points,weights)))
    result = set()
    for group in bases:
        dual, weights = frame(group)
        denom = lcm(*weights)
        target = tuple(zip(*(tuple(value*(denom//weight) for value in col) for col,weight in zip(dual,weights))))
        for src in sources:
            rows = [tuple(sum(left*right for left,right in zip(row,col)) for col in zip(*src)) for row in target]
            divisor = gcd(*(value for row in rows for value in row))
            rows = [min(tuple(value//divisor for value in row),tuple(-value//divisor for value in row)) for row in rows]
            result.add(tuple(value for row in [rows[0],*sorted(rows[1:])] for value in row))
    return sorted(result)


def successors(seed, transforms, threshold=5):
    center, big, small = seed
    found = {}
    for aa,ab,ac,ba,bb,bc,ca,cb,cc in transforms:
        mid = abs(aa*center+ab*big+ac*small)
        left = abs(ba*center+bb*big+bc*small)
        right = abs(ca*center+cb*big+cc*small)
        if not mid or not left or not right or left in (right,2*right) or right==2*left:
            continue
        common = gcd(mid,left,right)
        mid,left,right = mid//common,left//common,right//common
        squares = 0
        for index,cell in enumerate((mid,mid-left,mid+left,mid-right,mid+right,mid-left-right,mid+left+right,mid-left+right,mid+left-right)):
            squares += cell >= 0 and isqrt(cell)**2 == cell
            if squares + 8-index < threshold:
                break
        if squares >= threshold:
            found[mid,max(left,right),min(left,right)] = squares
    return found


def study(depth, cross_bridges=False):
    known = (180625,138600,41496)
    transforms = matrices()
    frontier = {known}
    visited = set()
    bridges = set()
    winners = set()
    for layer in range(1,depth+1):
        next_layer = set()
        for seed in sorted(frontier):
            all_states = successors(seed,transforms,4)
            bridges.update(key for key,count in all_states.items() if count == 4)
            states = {key:count for key,count in all_states.items() if count >= 5}
            if seed == known:
                near, old_hits = run(known)
                assert {key for key,count in states.items() if count >= 6} == near
                assert sum(count==5 for count in states.values()) == 27 and old_hits == {known}
            next_layer.update(states)
            winners.update(key for key,count in states.items() if count >= 7)
        visited.update(frontier)
        frontier = next_layer - visited
        print('depth',layer,'expanded',len(visited),'frontier',len(frontier),'winners',sorted(winners),flush=True)
        if not frontier:
            break
    if not frontier:
        filters = {}
        for seed in sorted(bridges):
            residues = tuple(value%24 for value in seed)
            if residues not in filters:
                filters[residues] = [matrix for matrix in transforms if all(
                    sum(value*residue for value,residue in zip(row,residues))%24 == 0
                    for row in (matrix[3:6],matrix[6:9]))]
            winners.update(successors(seed,filters[residues],7))
        print('four-square bridges:',len(bridges),'seven-square destinations:',sorted(winners),flush=True)
        if cross_bridges:
            arrivals = set()
            for bridge in sorted(bridges):
                states = successors(bridge,transforms,5)
                arrivals.update(states)
                winners.update(key for key,count in states.items() if count >= 7)
            frontier = arrivals - visited
            print('new immediate arrivals:',len(frontier),flush=True)
            crossed = set()
            while frontier:
                further = set()
                for seed in sorted(frontier):
                    states = successors(seed,transforms,5)
                    further.update(states)
                    winners.update(key for key,count in states.items() if count >= 7)
                crossed.update(frontier)
                frontier = further - crossed - visited
                print('expanded beyond bridges:',len(crossed),'pending:',len(frontier),flush=True)
            print('one-bridge closure:',len(visited | crossed),'seven-square winners:',sorted(winners),flush=True)
            if '--isolated' in argv:
                processed_high = set(visited)
                processed_low = set(bridges)
                frontier = set(crossed)
                while frontier:
                    high,low = set(),set()
                    for seed in frontier:
                        for key,count in successors(seed,transforms,4).items():
                            (high if count >= 5 else low).add(key)
                            if count >= 7:
                                winners.add(key)
                    processed_high.update(frontier)
                    for seed in low - processed_low:
                        states = successors(seed,transforms,5)
                        high.update(states)
                        winners.update(key for key,count in states.items() if count >= 7)
                    processed_low.update(low)
                    frontier = high - processed_high
                    print('isolated bridges: high',len(processed_high),'low',len(processed_low),'pending',len(frontier),flush=True)
                print('isolated-bridge winners:',sorted(winners))


if __name__ == '__main__':
    study(int(argv[1]) if len(argv)>1 else 3, '--cross' in argv[2:])
