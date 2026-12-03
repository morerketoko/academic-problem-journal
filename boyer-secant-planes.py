from itertools import combinations,product
from math import isqrt
from sys import argv


slots=[(i,j) for i,j in product((-1,0,1),repeat=2) if (z:=180625+138600*i+41496*j)>=0 and isqrt(z)**2==z]
roots=[isqrt(180625+138600*i+41496*j) for i,j in slots]
print('read("boyer-secant-planes.gp");')
matrix='['+';'.join(f'1,{i},{j}' for i,j in slots)+']'
print(f"base={roots}~;evalmat={matrix};quot=matker(evalmat~)~;")
print('if(matsize(quot)!=[4,7] || mix(base,base)!=[0,0,0,0]~ || evalmat*[180625,138600,41496]~!=apply(z->z^2,base),error("Bremner control"));')
families=[[],[]]
for axis in (0,1):
    groups=[pt[axis]+1 for pt in slots];first={groups.index(j) for j in (0,1,2)}
    for signs in product((-1,1),repeat=7-len(first)):
        s=iter(signs);rows=[(1 if k in first else next(s))* (groups[k]+1) for k in range(7)]
        families[axis].append(rows)
        if '--signed' in argv:print('signpencil('+str(rows)+');')
        elif not {'--mixed','--parallel','--constant'}&set(argv):print('pencil('+str(rows)+');')
if '--constant' in argv:
    print('read("boyer-secant-mixed.gp");read("boyer-secant-degenerate.gp");base=vector(7,i,1)~;')
    for first,second in combinations(families[0]+families[1],2):print(f'degpair({first},{second});')
    print('print([total,dcounts,#moving,visits,openpts,isolated]);')
elif {'--mixed','--parallel'}&set(argv):
    print('read("boyer-secant-mixed.gp");')
    pairs=product(*families) if '--mixed' in argv else (pair for group in families for pair in combinations(group,2))
    for first,second in pairs:print(f'crosspair({first},{second});')
    print('print([total,free,vertical,params,residual,hits]);')
    print('print([branches,boundary,repeated,fixedshape]);')
elif '--signed' in argv:print('threebase();print([total,free,params,residual,hits]);print([fixedsign,edgesign,dupsign]);')
else:print('print([total,inside,free,finite,params,residual,hits]);')
