read("boyer_phase_descent.gp");
badcorner(prime)={my(bad=[]);for(ww=1,prime-1,my(aa=2-Mod(ww,prime)^-2,dd=2-Mod(ww,prime)^2);if(issquare(aa),next);if(!sum(zz=0,prime-1,prod(sign=-1,1,issquare(aa*zz^2+2*sign*zz+dd))),bad=concat(bad,ww)));return(bad)};
torscoords(curve)={my(tors=elltors(curve),group=[[0]],old);for(idx=1,#tors[2],old=group;group=concat(vector(tors[2][idx],pos,vector(#old,sub,elladd(curve,old[sub],ellmul(curve,tors[3][idx],pos-1))))));return(Set(vector(#group-1,idx,group[idx+1][1])))};
factorcase(w,rho,side)={
  my(aa=2-1/w^2,dd=2-rho^2*w^2,step=2*rho,curve,coords,candidates=[],forms,cert,root,known=0,hits=[]);
  if(rho==1 && w==1,return([1,[]]));
  if(rho==1 && valuation(w,59)==0 && setsearch([9,13,46,50],lift(Mod(w,59))),return([1,[]]));
  curve=ellinit([0,2*aa*dd-step^2,0,(aa*dd)^2,0]);if(!#curve,error("singular"));
  forms=vector(3,idx,aa*x^2+(side+2*(idx-2))*x+dd);
  my(masks=localrows(concat(forms,[1+x^2,1+x^2])));if(sum(idx=1,#masks,!#select(bits->bitand(bits,7)==7,masks[idx])),return([1,[]]));
  if(ellrank(curve)[2]==0,known=1;coords=torscoords(curve);for(idx=1,#coords,if(issquare(coords[idx]/aa^2,&root),candidates=setunion(candidates,[abs(root)]))),
    for(one=1,2,for(two=one+1,3,cert=quarticfinite(forms[one]*forms[two]);if(cert[1],known=1;candidates=cert[2];break(2)))));
  if(!known,return([0,[]]));
  for(idx=1,#candidates,my(zz=candidates[idx],center=1+zz^2,off=aa*zz^2+side*zz+dd-center,delta=2*zz,cells);if(zz<=0 || sum(pos=1,3,issquare(subst(forms[pos],x,zz)))!=3,next);cells=Set(vector(9,pos,center+((pos-1)\3-1)*off+((pos-1)%3-1)*delta));if(#cells!=9,next);if(sum(pos=1,9,issquare(cells[pos]))<7,error("grid"));hits=setunion(hits,[cells/content(cells)]));return([1,hits]);
};
factorband(bound)={my(counts=vector(3),total=0,hits=[],out,params=[[1,0],[1/2,1],[1/2,-1]]);for(num=1,bound,for(den=1,bound,if(gcd(num,den)!=1,next);total++;for(idx=1,3,out=factorcase(num/den,params[idx][1],params[idx][2]);counts[idx]+=out[1];hits=setunion(hits,out[2]))));print([bound,total,counts,hits])};
