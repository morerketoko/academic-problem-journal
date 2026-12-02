harm(order)=(x^(2*order)-x^(-2*order))/(2*I);
gridcount(center,left,right)={my(cells=Set(vector(9,idx,center+((idx-1)\3-1)*left+((idx-1)%3-1)*right)));if(#cells!=9,return(0));return(sum(idx=1,9,issquare(cells[idx])))};
raygrid(prime,expo,major,minor)={
  my(pp,center=prime^(2*major*expo),first,second,layouts);
  for(coord=1,sqrtint(prime),if(issquare(prime-coord^2,&pp),pp=coord+I*pp;break));if(norm(pp)!=prime,error("norm"));
  first=abs(imag(pp^(4*major*expo)));second=prime^(2*(major-minor)*expo)*abs(imag(pp^(4*minor*expo)));
  layouts=[[first,second],[(first+second)/2,(first-second)/2],[first,first-second],[first,first+second],[second,second-first],[second,second+first]];
  return(vecmax(vector(6,idx,gridcount(center,layouts[idx][1],layouts[idx][2]))));
};
scan(rad,ord,lead,half)={
  my(series,head=0,den=1,bound=3,coef,poly,scaled,fac,prime,constant,shifted,basepoly,slope);
  series=lead*sqrt(subst(rad,x,1/x)*x^(2*ord)/lead^2+O(x^ord));
  for(idx=0,ord-1,coef=polcoef(series,idx);head+=coef*x^(ord-idx)+conj(coef)*x^(idx-ord);den=lcm(den,lcm(denominator(real(coef)),denominator(imag(coef))));bound+=2*(abs(real(coef))+abs(imag(coef))));
  if(den!=2^valuation(den,2),error("nondyadic"));
  basepoly=Pol((den^2*(head^2-rad))*x^(2*ord));slope=Pol(2*den*head*x^(2*ord));
  for(shift=-floor(den*bound),floor(den*bound),poly=basepoly+shift*slope+shift^2*x^(2*ord);if(!poly,error("square identity"));
    coef=pollead(poly);constant=polcoef(poly,valuation(poly,x));scaled=gcd(norm(coef),norm(constant));if(denominator(scaled)!=1,error("nonintegral endpoint"));
    fac=factorint(numerator(scaled));for(row=1,matsize(fac)[1],prime=fac[row,1];if(prime%4==1 && (!half || prime%8==1),for(expo=1,fac[row,2],candidates=setunion(candidates,[[prime,expo]]))));shifts++);
};
ray(major,minor)={
  my(first=harm(major),second=harm(minor),rad,lead,counts);
  candidates=[];shifts=0;
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,scan(1+aa*first+bb*second,major,(1-aa*I)/2,0)));
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,rad=(1+aa*(first+second)/2)*(1+bb*(first-second)/2);lead=if(aa==bb,I/4,1/4);scan(rad,2*major,lead,1)));
  counts=vector(#candidates,idx,raygrid(candidates[idx][1],candidates[idx][2],major,minor));print([major,minor,shifts,#counts,if(#counts,vecmax(counts),0)]);if(#counts && vecmax(counts)>=7,print(select(pair->raygrid(pair[1],pair[2],major,minor)>=7,candidates)));
};
if(gridcount(180625,138600,41496)!=7,error("positive control"));
