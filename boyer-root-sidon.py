from itertools import combinations,permutations,product
from runpy import run_path
from pathlib import Path


data=run_path('boyer-root-four.py')
grid,area,relation=data['grid'],data['area'],data['relation']
print(Path('boyer-paired-direction.gp').read_text().split('obstruction(forms)=')[0]);print('read("boyer-root-sidon.gp");')
for points in permutations(grid,4):
    if any(tuple((a*y,b*x) if flip else (a*x,b*y) for x,y in points)<points
           for a,b,flip in product((-1,1),(-1,1),(False,True))):continue
    inds=next(indices for indices in combinations(range(4),3) if area(*(points[i] for i in indices)))
    start,mid,end=(points[i] for i in inds)
    det=area(start,mid,end)
    weights=[[area(start,pt,end),area(start,mid,pt)] for pt in grid]
    print('sidon('+','.join(map(str,(list(relation(points)),[i+1 for i in inds],det,weights,[j+1 for j,pt in enumerate(grid) if pt not in points])))+');')
print('print([layouts,parallel,duplicate,hist,solved,found,bounded]);')
