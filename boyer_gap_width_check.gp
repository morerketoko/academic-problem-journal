read("boyer_twisted_ray.gp");
widthcheck(major,gap,aa,bb,signa,signb)={
  my(unitA=splitphase(5)^aa,unitB=splitphase(5)^bb,leading=if(signa==signb,I/4,1/4)*unitA^2,topU=unitA^2/(2*I),topV=unitB^2*t/(2*I),top=signa*signb*(topU+topV)*(topU-topV)/4,cut=(2*major-1)\(2*gap),series=leading*sqrt(top/leading^2+O(t^(cut+1))),head=sum(idx=0,cut,polcoef(series,idx)*x^2*y^(-2*idx)),uu=(unitA^2*x^2-conj(unitA)^2*x^-2)/(2*I),vv=(unitB^2*x^2*y^-2-conj(unitB)^2*x^-2*y^2)/(2*I),rad=(1+signa*(uu+vv)/2)*(1+signb*(uu-vv)/2),full=head+substvec(conj(head),[x,y],[1/x,1/y]),poly=(full+3)^2-rad,spec=substvec(poly,[x,y],[t^major,t^gap]));
  if(!spec || valuation(poly,x)< -4 || poldegree(poly,x)>4,error("width/identity"));return([major,gap,cut,valuation(poly,x),poldegree(poly,x)]);
};
