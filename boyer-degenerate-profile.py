from collections import Counter
from itertools import combinations,product
from pathlib import Path


grid=tuple(product((-1,0,1),repeat=2));profile=Counter()
for slots in combinations(grid,7):
    for a,b in ((1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1),(1,2),(1,-2)):
        levels=sorted({a*i+b*j for i,j in slots});v=tuple(j-levels[0] for j in levels)
        if len(v)==3:
            assert v[2]==2*v[1];profile['conic']+=1
        elif any(all(start+step*k in v for k in range(4)) for start in v for step in (1,2)):
            profile['four AP']+=1
        else:profile[min(v,tuple(v[-1]-j for j in v[::-1]))]+=1
assert sum(profile.values())==288 and profile[(0,1,2,4)]==4 and profile[(0,1,2,4,5)]==8
print('print("'+str(profile).replace('"','')+'");')
print(Path('boyer-paired-direction.gp').read_text().split('obstruction(forms)=')[0])
print('a=quarticsieve(x*(x+1)*(x+4)*(x+5));if(!a || Set(a[1])!=Set([-5,-4,-5/2,-1,0]),error("quartic"));print(a);')
print('f=x*(x+1)*(x+2)*(x+4);[e,d,c,b,a]=Vecrev(f);ii=12*a*e-3*b*d+c^2;jj=72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3;E=ellminimalmodel(ellinit([-27*ii,-27*jj]));print([E.a1,E.a2,E.a3,E.a4,E.a6,ellrank(E),elltors(E)]);')
