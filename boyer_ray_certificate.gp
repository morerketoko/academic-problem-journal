harm(order)=(x^(2*order)-x^(-2*order))/(2*I);
gridcount(center,left,right)={my(cells=Set(vector(9,idx,center+((idx-1)\3-1)*left+((idx-1)%3-1)*right)));if(#cells!=9,return(0));return(sum(idx=1,9,issquare(cells[idx])))};
raygrid(prime,expo,major,minor)={
  my(pp,center=prime^(2*major*expo),first,second,layouts);
  pp=qfbsolve(Qfb(1,0,1),prime);pp=pp[1]+I*pp[2];if(norm(pp)!=prime,error("norm"));
  first=abs(imag(pp^(4*major*expo)));second=prime^(2*(major-minor)*expo)*abs(imag(pp^(4*minor*expo)));
  layouts=[[first,second],[(first+second)/2,(first-second)/2],[first,first-second],[first,first+second],[second,second-first],[second,second+first]];
  return(vecmax(vector(6,idx,gridcount(center,layouts[idx][1],layouts[idx][2]))));
};
raymask(head,ord,den,modu)={
  my(mask=vector(modu),coef=vector(ord,idx,den*polcoef(head,idx)),part,unit,tracepart);
  for(rr=0,modu-1,forstep(ii=0,modu-1,if(modu==3,1,gcd(modu,4)),if((rr^2+ii^2-1)%modu,next);
    unit=Mod(rr,modu)+I*Mod(ii,modu);part=0;forstep(idx=ord,1,-1,part=(part+coef[idx])*unit);tracepart=lift(2*real(part));
    mask[1+(den-tracepart)%modu]=1;if(modu==3,mask[1+(-den-tracepart)%modu]=1)));
  return(mask);
};
inertmask(head,rad,ord,den,prime)={
  my(mask=vector(prime),unit,tracepart,value,root,shift,scale=x^(2*ord),pos=Pol(head*scale),target=Pol(rad*scale),invscale);
  for(rr=0,prime-1,for(ii=0,prime-1,if((rr^2+ii^2-1)%prime,next);
    unit=Mod(rr,prime)+I*Mod(ii,prime);invscale=conj(unit)^(2*ord);tracepart=lift(real(den*subst(pos,x,unit)*invscale));value=lift(real(subst(target,x,unit)*invscale));
    for(root=0,prime-1,if((root^2-value)%prime==0,shift=(den*root-tracepart)%prime;mask[1+shift]=1))));return(mask);
};
scan(rad,ord,lead,half,{localfilter=0},{extra=1})={
  my(series,head=0,den=1,bound=3,coef,poly,scaled,fac,prime,constant,shifted,basepoly,slope);
  series=lead*sqrt(subst(rad,x,1/x)*x^(2*ord)/lead^2+O(x^ord));
  for(idx=0,ord-1,coef=polcoef(series,idx);head+=coef*x^(ord-idx)+conj(coef)*x^(idx-ord);den=lcm(den,lcm(denominator(real(coef)),denominator(imag(coef))));bound+=2*(abs(real(coef))+abs(imag(coef))));
  if(extra==1 && den!=2^valuation(den,2),error("nondyadic"));den=lcm(den,extra);
  basepoly=Pol((den^2*(head^2-rad))*x^(2*ord));slope=Pol(2*den*head*x^(2*ord));
  my(mod2=min(2^(1+valuation(den,2)),256),mask2,mask3);if(localfilter,mask2=raymask(head,ord,den,mod2);mask3=raymask(head,ord,den,3));
  my(inert=[7,11,19,23,31,43],masks);if(localfilter>=2,masks=vector(#inert,idx,inertmask(head,rad,ord,den,inert[idx])));
  for(shift=-floor(den*bound),floor(den*bound),if(localfilter && (!mask2[1+shift%mod2] || !mask3[1+shift%3]),next);if(localfilter>=2 && !prod(idx=1,#inert,masks[idx][1+shift%inert[idx]]),next);poly=basepoly+shift*slope+shift^2*x^(2*ord);if(!poly,error("square identity"));
    coef=pollead(poly);constant=polcoef(poly,valuation(poly,x));scaled=gcd(norm(coef),norm(constant));if(denominator(scaled)!=1,error("nonintegral endpoint"));
    fac=factorint(numerator(scaled));for(row=1,matsize(fac)[1],prime=fac[row,1];if(prime%4==1 && (!half || prime%8==1),for(expo=1,fac[row,2],candidates=setunion(candidates,[[prime,expo]]))));shifts++);
};
ray(major,minor,{localfilter=0})={
  my(first=harm(major),second=harm(minor),rad,lead,counts);
  candidates=[];shifts=0;
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,scan(1+aa*first+bb*second,major,(1-aa*I)/2,0,localfilter)));
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,rad=(1+aa*(first+second)/2)*(1+bb*(first-second)/2);lead=if(aa==bb,I/4,1/4);scan(rad,2*major,lead,1,localfilter)));
  counts=vector(#candidates,idx,raygrid(candidates[idx][1],candidates[idx][2],major,minor));print([major,minor,shifts,#counts,if(#counts,vecmax(counts),0)]);if(#counts && vecmax(counts)>=7,print(select(pair->raygrid(pair[1],pair[2],major,minor)>=7,candidates)));
};
if(gridcount(180625,138600,41496)!=7,error("positive control"));
