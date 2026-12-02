from functools import cache
from hashlib import sha256
from itertools import combinations
from math import gcd
from subprocess import run
from urllib.request import urlopen


TABLE = 'https://verso.mat.uam.es/~enrique.gonzalez.jimenez/research/tables/rudin/TB5.sage'


def scan(bound=24, gp=None):
    tables = {}
    for size in (5, 6, 7):
        with urlopen(TABLE.replace('TB5', f'TB{size}'), timeout=30) as response:
            raw = response.read()
        name, data = raw.decode('ascii').strip().split('=', 1)
        assert name.strip() == f'TB{size}'
        tokens = data.strip()[1:-1].split(',')
        assert data.startswith('[') and data.endswith(']')
        tables[size] = {int(token) for token in tokens if token.strip()}
        print(size, len(tables[size]), sha256(raw).hexdigest())
    assert 167 in tables[5]

    @cache
    def forbidden(indices):
        delta = tuple(value - indices[0] for value in indices)
        step = gcd(*delta)
        reduced = tuple(value // step for value in delta)
        span = reduced[-1]
        return span <= 51 and all(code not in tables[len(indices)] for code in (
            sum(1 << value for value in reduced),
            sum(1 << (span - value) for value in reduced)))

    def survivors(major, minor):
        slots = sorted(row * major + col * minor for row in (-1, 0, 1) for col in (-1, 0, 1))
        return [mask for mask in combinations(slots, 7)
                if not any(forbidden(group) for size in (7, 6, 5) for group in combinations(mask, size))]

    totals = [0, 0, 0]
    first = None
    pending = []
    for major in range(3, bound + 1):
        for minor in range(1, major):
            if gcd(major, minor) != 1:
                continue
            left = survivors(major, minor)
            pending.extend((major, minor, list(mask)) for mask in left)
            totals = [totals[0] + 1, totals[1] + (not left), totals[2] + len(left)]
            if left and first is None:
                first = major, minor, len(left)
    assert (-1072, -825, -578, -247, 0, 578, 825) in survivors(825, 247)
    print(bound, totals, first)
    if gp:
        code = ['read("boyer_ratio_dual.gp");',
                'checkmask(v)={forsubset(7,idx,if(#idx==4||#idx==6,my(w=vecextract(v,idx),r);r=if(#idx==4,quartcert(w),sixcert(w));if(!r[1]&&#idx==6,r=dualcert(w));if(r[1],foreach(r[2],z,if(z>0,my(h=apply(k->z+k,v));if(vecmin(h)>=0&&prod(i=1,7,prod(j=i+1,7,issquare(h[i]*h[j]))),return(1))));return(0))));1};']
        code.extend(f'print(checkmask({mask}));' for _, _, mask in pending)
        result = run([gp, '-fq'], input='\n'.join(code)+'\n', text=True, capture_output=True, check=True)
        assert not result.stderr.strip(), result.stderr
        flags = result.stdout.split()
        assert len(flags) == len(pending) and set(flags) <= {'0', '1'}
        left = [item for item, flag in zip(pending, flags) if flag == '1']
        print('combined', totals[0]-len({(a,b) for a,b,_ in left}), len(left), left[:1])
        from boyer_rudin_points import published_points, finite_centers
        rows = published_points()
        final = []
        for major, minor, mask in left:
            centers = finite_centers(mask, rows)
            if centers is None or centers:
                final.append((major, minor, mask, centers))
        print('with solved points', totals[0]-len({v[:2] for v in final}), len(final), final[:1])
        print('finite hits', [v for v in final if v[3]])
        return final


if __name__ == '__main__':
    from sys import argv
    scan(int(argv[1]) if len(argv) > 1 else 24, argv[2] if len(argv)>2 else None)
