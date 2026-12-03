from itertools import combinations
from runpy import run_path


def commands():
    for det,weights in run_path('boyer-root-window.py')['layouts']():
        forms=[f'(x^2+({2*(s+2*t)})*x+({det*(s+4*t)}))' for s,t in weights]
        extra=[j+1 for j,pt in enumerate(weights) if pt not in ((0,0),(det,0),(0,det))]
        for subset in combinations(extra,4):
            yield 'aptest(['+','.join(forms)+'],'+str(list(subset))+');'


if __name__=='__main__':
    from pathlib import Path
    from sys import argv
    source=Path('boyer-paired-direction.gp').read_text().split('obstruction(forms)=')[0]
    print(source)
    if '--descent' in argv:
        print('descentmode=1;read("boyer-root-ap-conic.gp");')
    else:print('descentmode=0;')
    print('read("boyer-root-ap.gp");')
    print(*commands(),sep='\n');print('print([pairs,solved,left,#cache,hits,#pointcache,bounded]);')
    if '--descent' in argv:print('print([coneligible,consolved,conhits]);')
